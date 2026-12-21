# Note 121 — Cycle 120 (Slot 0): Multi-Species Gas–Vapor Mixtures & Non-Condensable Gas (NCG) Condensation Suppression

**Date:** 2026-12-21  
**Cycle / Slot:** Cycle 120 (Slot 0 — Research & Synthesis for Build Slice 31)  
**Target Build Slice:** Build Slice 31 (Cycle 123: Multi-Species NCG Mixture + Pressure-Driven Rayleigh–Plesset Cavitation)

---

## 1. Problem Statement & Motivation

Build Slice 29 implemented single-component 3-phase boiling, drift-flux vapor buoyancy, and symmetric Ranz–Marshall subcooled bulk condensation (`evalRanzMarshallCondConductance`), assuming pure vapor ($W_g = 0$, $P_v = P_{\text{tot}}$, constant $T_{\text{sat}}$). In real engineering and scientific flows — power-plant condensers, nuclear containment cooling, cryogenic/propellant tanks, and marine hydrofoil cavitation — even **1%–5% non-condensable gas (NCG, e.g., air, $\text{N}_2$, $\text{O}_2$, $\text{CO}_2$, $\text{He}$)** suppresses condensation heat transfer by **50%–95%** and alters cavitation bubble collapse via dissolved-gas exsolution and polytropic cushioning.

This note develops the exact, zero-allocation, SPD-compatible physics and numerical formulation for:
1. **Thermodynamic saturation curves & Dalton partial-pressure dew-point depression** ($P_{\text{sat}}(T)$, $T_{\text{sat}}(P)$ via generic Clausius–Clapeyron and NIST Antoine water presets).
2. **Interfacial NCG diffusion-layer condensation suppression** (exact analytical-Newton Colburn–Hougen 1934 vs Peterson–Schrock–Kageyama 1993 log-mean $k_{\text{cond}}$ vs Uchida 1965 experimental benchmark).
3. **Henry's Law dissolved/free NCG partitioning** (Sander 2023 van 't Hoff constants) feeding both condensation suppression and Cycle 121 cavitation bubble nuclei/cushioning.
4. **Conservative, positivity-preserving PBF species diffusion & SPD thermal PCG integration** with zero overhead when disabled.

---

## 2. Cartograph Registry & Library Audit

Audited `.cartograph/departments/` (no physics department present) and searched `.cartograph/library/` across all `widget.json` manifests for `cavitat|bubble|rayleigh|plesset|condens|vapor|species|mixture|hydrofoil|boil`:
- **Matches found (3 existing Nim widgets, all owned by `nim-physics`):**
  - `universal-rheology3d-nim` (v1.11.0): already holds Slice 29 `ThermalPhaseDef`, `VaporPlumeDef`, `evalVoidFraction`, and `evalRanzMarshallCondConductance`. **Best fit to extend** in Slice 31 with `NcgMixtureDef`, saturation curves, Colburn–Hougen/Peterson suppression, and Henry's law partition.
  - `universal-pbf-fluid3d-nim` (v1.12.0): holds lazy `vaporFrac` and `applyThermalImplicitPcg`. **Best fit to extend** with lazy `gasFrac`, conservative M-matrix SPD species diffusion PCG, and NCG-suppressed condensation edges.
  - `universal-fluid-coupling3d-nim` (v1.13.0): holds conjugate wall boiling/radiation coupling. **Best fit to extend** in Cycle 121–122 with hydrofoil cavitation collapse pressure impulses and NCG-suppressed wall condensation.
- **No standalone multi-species NCG or Rayleigh–Plesset cavitation widgets exist** in `.cartograph/library/`; Slice 31 will extend the three existing widgets rather than creating duplicates.

---

## 3. Physics & Mathematical Formulation

### 3.1 Saturation Pressure & Dew-Point Inversion

Let $R_u = 8.31446261815324\ \text{J/(mol}\cdot\text{K)}$. We support two `SatCurveKind` models, both with exact closed-form analytical inverse $T_{\text{sat}}(P)$ and analytical derivative $dP_{\text{sat}}/dT$:

1. **Generic Clausius–Clapeyron (`sckClausiusClapeyron` — arbitrary fluids):**
   $$P_{\text{sat}}(T) = P_{\text{ref}} \exp\!\left[\frac{h_{fg} M_v}{R_u}\left(\frac{1}{T_{\text{ref}}} - \frac{1}{T}\right)\right], \qquad \frac{dP_{\text{sat}}}{dT} = P_{\text{sat}}(T) \frac{h_{fg} M_v}{R_u T^2}$$
   $$T_{\text{sat}}(P) = \left[\frac{1}{T_{\text{ref}}} - \frac{R_u}{h_{fg} M_v}\ln\!\left(\frac{P}{P_{\text{ref}}}\right)\right]^{-1}$$

2. **NIST Antoine Water Preset (`sckAntoineWater`, 274–374 K, NIST Chemistry WebBook):**
   Converted from $\log_{10}(P/\text{mmHg}) = 8.07131 - 1730.63 / (T_{^\circ\text{C}} + 233.426)$ to SI (Pa, K):
   $$P_{\text{sat}}(T) = 133.322387415 \times 10^{8.07131 - \frac{1730.63}{T - 39.724}}, \qquad \frac{dP_{\text{sat}}}{dT} = P_{\text{sat}}(T)\,\frac{\ln(10)\cdot 1730.63}{(T - 39.724)^2}$$
   $$T_{\text{sat}}(P) = 39.724 + \frac{1730.63}{8.07131 - \log_{10}(P / 133.322387415)}$$

For a gas–vapor mixture with NCG mass fraction $W_g \in [0, 1]$ and molar masses $M_v, M_g$, Dalton's law gives:
$$y_g = \frac{W_g / M_g}{W_g / M_g + (1 - W_g)/M_v}, \qquad y_v = 1 - y_g, \qquad P_v = y_v P_{\text{tot}}, \qquad T_{\text{dew}} = T_{\text{sat}}(P_v)$$
Condensation is **thermodynamically forbidden** whenever the cold sink satisfies $T_w \ge T_{\text{dew}}$ ($h_{\text{eff}} = 0$).

### 3.2 Interfacial Diffusion-Layer Condensation Suppression

#### Colburn & Hougen (1934) Exact Interfacial Balance
In steady film condensation through a stagnant NCG diffusion layer of Sherwood conductance $\text{Sh}/L$, the interface temperature $T_i \in [T_w, T_{\text{dew}}]$ satisfies:
$$r(T_i) \equiv h_{\text{pure}}(T_i - T_w) - \left[h_{\text{conv}}(T_{\text{dew}} - T_i) + N_v(T_i)\, M_v h_{fg}\right] = 0$$
where the Stefan molar suction flux is:
$$N_v(T_i) = \frac{P_{\text{tot}}}{R_u T_{\text{avg}}} \left(\frac{\text{Sh}}{L}\right) D_{vg}(P_{\text{tot}}, T_{\text{avg}}) \ln\!\left(\frac{1 - y_{v,i}(T_i)}{1 - y_{v,b}}\right), \qquad y_{v,i}(T_i) = \frac{P_{\text{sat}}(T_i)}{P_{\text{tot}}}$$
with binary diffusivity scaling $D_{vg}(P, T) = D_{vg,\text{ref}} (P_{\text{ref}}/P)(T_{\text{avg}}/T_{\text{ref}})^{1.75}$ (Fuller–Schettler–Giddings 1966) and sensible gas conductance $h_{\text{conv}} = (\text{Sh}/L) k_g (\text{Pr}_g / \text{Sc}_g)^{1/3}$.

**Monotonicity & Analytical Newton–Bisection:** Because $dP_{\text{sat}}/dT > 0$, $y_{g,i}(T_i) = 1 - P_{\text{sat}}(T_i)/P_{\text{tot}}$ is strictly decreasing in $T_i$, so $N_v(T_i)$ is strictly decreasing and $r'(T_i) > h_{\text{pure}} + h_{\text{conv}} > 0$ everywhere on $[T_w, T_{\text{dew}}]$. With $r(T_w) < 0$ and $r(T_{\text{dew}}) > 0$, **bracketed analytical-derivative Newton–bisection in `float64`** is unconditionally convergent and reaches $10^{-9}$ relative residual in **3–4 iterations** identically in `float64` and `float32`.

#### Peterson, Schrock & Kageyama (1993) Diffusion-Layer Conductivity
Multiplying Stefan's flux by $\ln(y_{v,b}/y_{v,i})/\ln(y_{v,b}/y_{v,i})$ and applying Clausius–Clapeyron yields the closed-form condensation conductivity:
$$k_{\text{cond}} = \frac{1}{\phi_{12}} \frac{h_{fg}^2 P_{\text{tot}} M_v^2 D_{vg}}{R_u^2 T_{\text{avg}}^3}, \qquad \phi_{12} = \frac{\ln(y_{v,b}/y_{v,i})}{\ln(y_{g,i}/y_{g,b})}, \qquad h_{\text{eff,Pet}} = \frac{h_{\text{pure}}\, ((\text{Sh}/L) k_{\text{cond}} + h_{\text{conv}})}{h_{\text{pure}} + (\text{Sh}/L) k_{\text{cond}} + h_{\text{conv}}}$$
**Critical Empirical Discovery (Section 4):** Using the bulk-linearized limit $\phi_{12} \to y_{g,b}/y_{v,b}$ **severely overpredicts** $h_{\text{eff}}$ at low $W_g$ and large subcooling (e.g., 7745 vs 672 W/(m$^2\cdot$K) at $W_g = 0.01$, $\Delta T = 40\text{ K}$) because it misses the strong interfacial NCG pile-up ($y_{g,i} \gg y_{g,b}$). By contrast, evaluating exact log-mean $\phi_{12}$ at the converged $T_i$ matches exact Colburn–Hougen to **3.19%–4.28%** across all $W_g \in [0.001, 0.80]$. Therefore, **Slice 31 should use analytical-Newton Colburn–Hougen** (only 3–4 scalar iterations, zero allocations, exact dew-point shutoff, exact $W_g \to 0$ pure-steam limit).

### 3.3 Henry's Law Dissolved / Free NCG Partition (Sander 2023)

Using Sander (2023) *ACP* 23, 10901–12440 van 't Hoff solubility for gases in water ($T^\ominus = 298.15\text{ K}$):
$$H(T) = H^\ominus \exp\!\left[\frac{-\Delta_{\text{sol}}H}{R}\left(\frac{1}{T} - \frac{1}{298.15}\right)\right], \qquad w_{g,\text{eq}}(P_g, T) = \frac{H(T)\, P_g\, M_g}{\rho_l}$$

| Gas Species | $M_g$ (kg/mol) | $H^\ominus$ (mol/(m$^3\cdot$Pa)) | $-\Delta_{\text{sol}}H/R$ (K) | Equilibrium at 1 atm, 298.15 K |
| :--- | :---: | :---: | :---: | :---: |
| $\text{N}_2$ | `0.028014` | `6.020e-6` | `1300` | 17.1 ppm |
| $\text{O}_2$ | `0.031999` | `1.283e-5` | `1700` | 41.6 ppm |
| $\text{CO}_2$ | `0.044010` | `3.356e-4` | `2400` | 1496 ppm |
| $\text{He}$ | `0.004003` | `3.652e-6` | `230` | 1.48 ppm |
| **Dry Air (eff.)** | `0.028970` | `7.600e-6` | `1400` | **23.28 ppm** (at $\rho_l=958.4$) |

For a PBF particle with total NCG mass fraction $f_g$ and vapor mass fraction $f_v$:
- In pure liquid ($f_v = 0$): $f_{g,\text{diss}} = \min(f_g, w_{g,\text{eq}}(P_{\text{tot}}, T))$, $f_{g,\text{free}} = f_g - f_{g,\text{diss}}$ (pressure drop below equilibrium exsolves free microbubbles directly into Cycle 121 cavitation!).
- In two-phase vapor+gas ($f_v > 0$): $f_{g,\text{free}} + (1 - f_v) w_{g,\text{eq}}(y_g(f_{g,\text{free}}) P_{\text{tot}}, T) = f_g$ is strictly monotone in $f_{g,\text{free}} \in [0, f_g]$ and has a unique root.

### 3.4 SPD Thermal PCG & Conservative Species Diffusion in PBF

1. **Zero-Overhead Lazy Storage:** Add `gasFrac*: seq[T]` and `mortonTmpGasFrac*: seq[T]` to `PbfFluidSystem[T]`; both remain `len == 0` when `not f.hasActiveNcg()`, guaranteeing bit-identical Slice 1–30 regression hashes.
2. **Symmetric Non-Negative Condensation Edge in `applyThermalImplicitPcg`:**
   For fluid pair $(i, j)$ with $f_{v,\max} = \max(f_{v,i}, f_{v,j}) > 0$:
   - Choose symmetric pair gas-phase NCG fraction $W_{g,ij}$ from the higher-$f_v$ particle (or $\max(W_{g,i}, W_{g,j})$ on ties).
   - Compute $T_{\text{cold}} = \min(T_i, T_j)$, $T_{\text{hot}} = \max(T_i, T_j)$, and $T_{\text{dew},ij} = T_{\text{sat}}((1 - y_{g,ij}) P_{\text{tot}})$.
   - If $T_{\text{cold}} \ge T_{\text{dew},ij}$, set $G_{\text{cond,eff},ij} = 0$ (exact dew-point shutoff).
   - Otherwise, compute `hEff` via `evalColburnHougenExact` using Ranz–Marshall heat–mass analogy $\text{Sh}/d_b = (2 + 0.6 \text{Re}^{1/2} \text{Sc}^{1/3})/d_b$, and scale by the driving-potential ratio:
     $$G_{\text{cond,eff},ij} = h_{\text{eff}}\, A_{\text{int},ij}\, \min\!\left(1,\, \frac{T_{\text{dew},ij} - T_{\text{cold}}}{\max(T_{\text{hot}} - T_{\text{cold}}, 10^{-6})}\right) \ge 0$$
   - Because $G_{\text{cond,eff},ij} = G_{\text{cond,eff},ji} \ge 0$, the monolithic thermal PCG matrix stays **strictly SPD**, conserves total enthalpy to machine precision, and naturally self-limits as steam condenses (since $f_g$ is conserved while $f_v$ shrinks, driving $W_g \uparrow$).
3. **Conservative M-Matrix Implicit Species Diffusion (`applySpeciesDiffusionImplicitPcg`):**
   Using Cleary harmonic diffusivity $D_{ij} = 2 D_i D_j / (D_i + D_j)$ over the existing PBF fluid-fluid neighbor graph:
   $$\left(m_i + \Delta t \sum_j G_{D,ij}\right) f_{g,i}^{n+1} - \Delta t \sum_j G_{D,ij} f_{g,j}^{n+1} = m_i f_{g,i}^n$$
   This system is a strictly diagonally dominant **M-matrix** (SPD), guaranteeing unconditional stability, exact total NCG mass conservation $\sum_i m_i f_{g,i}^{n+1} = \sum_i m_i f_{g,i}^n$, and discrete maximum principle $f_{g,i}^{n+1} \in [\min f_g^n, \max f_g^n] \subseteq [0, 1]$.

---

## 4. Empirical Nim 2.4.4 Verification Prototype Results

Executed in Nim 2.4.4 (`-d:release --mm:arc`) across both `float64` and `float32`:

### 4.1 Antoine Saturation Round-Trip ($T \in [280, 373.15]\text{ K}$)
- $P_{\text{sat}}(373.15\text{ K}) = 101336.53\text{ Pa}$ (vs $101325\text{ Pa}$ 1 atm; 0.011% error).
- Max round-trip $|T_{\text{sat}}(P_{\text{sat}}(T)) - T|$: **`0.000e+00 K` (`float64`)**, **`6.104e-06 K` (`float32`)**.

### 4.2 Analytical-Newton Colburn–Hougen vs Peterson (1993) vs Uchida (1965)
Condition: steam–air at $P_{\text{tot}} = 101325\text{ Pa}$, $h_{\text{pure}} = 10000\text{ W/(m}^2\cdot\text{K)}$, $T_w = 333.15\text{ K}$, $\text{Sh}/L = 120\text{ m}^{-1}$.
*Note:* In `float32`, finite-difference Newton took up to 24 iterations due to `eps = 1e-6` underflowing `float32` ULP at 350 K; switching to **analytical $dP_{\text{sat}}/dT$ in `float64`** reduced iterations to **3–4 identically in both `float64` and `float32`** (also note Nim style-insensitivity: avoid identifier `shL`, which collides with keyword `shl`).

| $W_g$ | $T_{\text{dew}}$ (K) | $T_i$ (K) | $h_{\text{CH}}$ (W/m$^2$K) | $h_{\text{Pet,exact}}$ | $h_{\text{Pet,lin}}$ | $h_{\text{Uchida}}$ | $h_{\text{CH}}/h_{\text{pure}}$ | Iters (`f64`/`f32`) |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `0.000` | `373.15` | `373.15` | `10000.0` | `10000.0` | `10000.0` | — | `1.0000` | `0 / 0` |
| `0.001` | `373.13` | `337.09` | `986.7` | `955.2` | `9719.5` | `47805.7` | `0.0987` | `4 / 4` |
| `0.010` | `372.97` | `335.83` | `672.0` | `649.4` | `7745.4` | `9478.3` | `0.0672` | `4 / 4` |
| `0.050` | `372.25` | `334.93` | `456.0` | `440.1` | `3976.5` | `2984.8` | `0.0456` | `4 / 4` |
| `0.100` | `371.29` | `334.54` | `364.6` | `351.7` | `2385.3` | `1769.1` | `0.0365` | `4 / 4` |
| `0.250` | `367.97` | `334.00` | `244.8` | `235.9` | `950.5` | `819.9` | `0.0245` | `4 / 4` |
| `0.500` | `360.18` | `333.56` | `151.3` | `145.5` | `342.9` | `380.0` | `0.0151` | `4 / 4` |
| `0.800` | `341.60` | `333.22` | `78.4` | `75.1` | `91.0` | `144.0` | `0.0078` | `3 / 3` |
| `0.950` | `314.50` | `333.15` | `0.0` | `0.0` | `20.3` | `48.4` | `0.0000` | `0 / 0` |

### 4.3 Henry's Law Solubility & Pressure-Drop Exsolution
- Air in water at 298.15 K, 1 atm: **`23.28 ppm`**; at 0.2 atm: **`4.59 ppm`** (exsolves **`18.68 ppm`** free gas microbubbles); at 363.15 K (90 °C), 1 atm: **`10.04 ppm`** (retrograde thermal solubility).

### 4.4 Implicit M-Matrix SPD Species Diffusion (64 cells, 40 steps, $D = 10^{-4}\text{ m}^2/\text{s}$)
- `float64`: `relMassErr = 3.543e-16`, `minFg = 5.919e-09 >= 0`, Gaussian variance error `0.000%`.
- `float32`: `relMassErr = 9.412e-08`, `minFg = 5.919e-09 >= 0`, Gaussian variance error `0.000%`.

---

## 5. Next Steps (Cycle 121, Slot 1)

1. Research **Pressure-Driven Cavitation (Rayleigh–Plesset / Schnerr–Sauer / Zwart–Gerber–Belamri)** coupled directly to this note's Henry's law free-gas nuclei ($f_{g,\text{free}}$) and polytropic gas cushion $P_{g0}(R_0/R)^{3\gamma}$.
2. Derive PBF local pressure reconstruction (hydrostatic + Lagrange multiplier $\lambda_i$ / Bernoulli dynamic drop) and momentum-conserving cavitation collapse pressure impulses on rigid and articulated hydrofoils.

---

## References
1. Colburn, A. P., & Hougen, O. A. (1934). Design of cooler condensers for mixtures of vapors with noncondensing gases. *Industrial & Engineering Chemistry*, 26(11), 1178–1182.
2. Peterson, P. F., Schrock, V. E., & Kageyama, T. (1993). Diffusion layer theory for turbulent vapor condensation with noncondensable gases. *ASME Journal of Heat Transfer*, 115(4), 998–1003.
3. Dehbi, A. A., Golay, M. W., & Kazimi, M. S. (1991). The effects of noncondensable gases on steam condensation under turbulent natural convection conditions. MIT PhD Thesis / *Nuclear Engineering and Design*.
4. Uchida, H., Oyama, A., & Togo, Y. (1965). Evaluation of post-incident cooling systems of light-water power reactors. *Proc. 3rd Int. Conf. Peaceful Uses of Atomic Energy*, Vol. 13, 93–104.
5. Sander, R. (2023). Compilation of Henry's law constants (version 5.0.0) for water as solvent. *Atmospheric Chemistry and Physics*, 23(19), 10901–12440. doi:10.5194/acp-23-10901-2023.
6. Bridgeman, O. C., & Aldrich, E. W. (1964). Vapor pressure tables for water. *ASME Journal of Heat Transfer*, 86(2), 279–286 (NIST Chemistry WebBook Antoine parameters).
