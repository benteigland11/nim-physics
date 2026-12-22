# Note 133 — Multi-Step Hydrocarbon–CO–CO₂ Combustion Kinetics & Soot Thermophoresis (Cycle 132, Slot 0 — Build Slice 34 Research Part A)

**Date:** 2026-12-22  
**Cycle / Slot:** Cycle 132 / Slot 0 (Build Slice 34 Research Part A)  
**Prototype:** `vault/prototypes/cycle132_multistep_comb_thermophoresis_proto.nim`  
**Cartograph Audit:** Searched `.cartograph/departments/` (only `woodworking`) and `.cartograph/library/` (`rg -l -i "combust|kinet|arrhenius|thermophor|soot|species|stiff|ode" .cartograph/library --glob "widget.json"`); confirmed zero standalone multi-step combustion or thermophoresis widgets exist. Planned Slice 34 Cartograph upgrades:
- `universal-rheology3d-nim` **v1.14.0 -> v1.15.0**: add `TwoStepCombustionDef[T]`, `evalTwoStepStoich`, `stepTwoStepCombustionRiccati`, `evalChemicalEnthalpyJ`, `evalElementalMassFractions`, `SootThermophoresisDef[T]`, `evalTalbotKth`, `evalSootThermophoreticCoeff`, and `evalFouledEmissivity`.
- `universal-pbf-fluid3d-nim` **v1.15.0 -> v1.16.0**: lazy Morton-permuted species SoA (`coFrac`, `co2Frac`, `h2oFrac`), 2-step combustion substep dispatch, and zero-alloc conservative flux-limited upwind pairwise SPH soot thermophoresis (`applySootThermophoresisSubstep`).
- `universal-fluid-coupling3d-nim` **v1.16.0 -> v1.17.0**: cold-wall thermophoretic soot deposition (`wallFoulVol`, `wallFoulMass`, `wallFoulThickness`) with Beer–Lambert radiative emissivity fouling feedback.

---

## 1. Motivation & Physical Gaps in Slice 32

Build Slice 32 (`128-slice32-build-results.md`) introduced luminous soot Planck/Rosseland/Felske–Tien optics, 2-band Gauss–Planck WSGGM, particle-cloud optics, and an unconditionally bounded 1-step global fuel oxidation model (`stepSootAndCombustionKinetics`). Two high-value combustion/radiation physics gaps remained open from Cycle 127:

1. **Multi-Step Hydrocarbon–CO–CO₂ Kinetics:** A 1-step global reaction ($\text{C}_n\text{H}_m + (n + m/4)\text{O}_2 \to n\text{CO}_2 + (m/2)\text{H}_2\text{O}$) cannot represent:
   - Intermediate carbon monoxide ($\text{CO}$) buildup in the flame zone and post-flame burnout;
   - **Cold-wall CO quenching** ($T \lesssim 1100\text{ K}$), where $\text{CO} \to \text{CO}_2$ freezes while partial oxidation persists;
   - **High-temperature $\text{CO}_2$ endothermic dissociation** ($\text{CO}_2 \rightleftharpoons \text{CO} + \tfrac{1}{2}\text{O}_2$ at $T \gtrsim 2200\text{ K}$), which self-limits adiabatic flame temperature and prevents the 200–350 K 1-step overshoot.
2. **Soot Thermophoresis & Cold-Wall Fouling:** Sub-micron soot aggregates ($d_p \sim 10\text{–}100\text{ nm}$, Knudsen number $\text{Kn} = 2\lambda_g/d_p \gtrsim 1$) drift down steep temperature gradients ($\mathbf{v}_{\text{th}} = -K_{\text{th}} (\nu / T) \nabla T$), depleting hot flame cores, forming a dust-free boundary layer next to hot walls ($T_w \ge T_g$), and depositing soot layers onto cooler walls ($T_w < T_g$) that darken reflective surfaces via Beer–Lambert optical fouling.

---

## 2. Exact 2-Step Westbrook–Dryer Kinetics & Cancellation-Free Riccati Integrator

### 2.1 IUPAC-Exact Stoichiometry for $\text{C}_n\text{H}_m$
Computing molecular weights directly from exact IUPAC atomic weights ($M_C = 12.011$, $M_H = 1.008$, $M_O = 15.9994\text{ g/mol}$) guarantees that all mass-conservation identities hold algebraically to machine precision ($\le 2.22 \times 10^{-16}$ in `float64`):

- **Reaction 1 (Irreversible partial fuel oxidation):**
  $$\text{C}_n\text{H}_m + \left(\frac{n}{2} + \frac{m}{4}\right)\text{O}_2 \xrightarrow{k_1} n\,\text{CO} + \frac{m}{2}\,\text{H}_2\text{O}$$
  $$s_{1,\text{O}_2} = \frac{(n/2 + m/4)M_{\text{O}_2}}{M_F}, \quad \nu_{1,\text{CO}} = \frac{n M_{\text{CO}}}{M_F}, \quad \nu_{1,\text{H}_2\text{O}} = \frac{(m/2)M_{\text{H}_2\text{O}}}{M_F}, \quad 1 + s_{1,\text{O}_2} \equiv \nu_{1,\text{CO}} + \nu_{1,\text{H}_2\text{O}}$$
- **Reaction 2 (Reversible CO oxidation / $\text{CO}_2$ dissociation; Westbrook & Dryer 1981; Dryer & Glassman 1973; Franzelli et al. 2012):**
  $$\text{CO} + \frac{1}{2}\text{O}_2 \underset{k_{2b}(T)}{\overset{k_{2f}(T)}{\rightleftharpoons}} \text{CO}_2$$
  $$s_{2,\text{O}_2} = \frac{0.5 M_{\text{O}_2}}{M_{\text{CO}}}, \quad \nu_{2,\text{CO}_2} = \frac{M_{\text{CO}_2}}{M_{\text{CO}}} \equiv 1 + s_{2,\text{O}_2}$$
  with Arrhenius rates $k_{2f}(T) = A_{2f} e^{-T_{a,2f}/T}$ and $k_{2b}(T) = A_{2b} e^{-T_{a,2b}/T}$, where $T_{a,2b} - T_{a,2f} = \Delta H_{2,\text{mol}} / R_u \approx 34{,}037\text{ K}$ enforces van 't Hoff equilibrium.
- **Exact First-Law Chemical Enthalpy Partition:**
  For $\text{CH}_4$ ($\Delta h_{\text{tot}} = 5.00 \times 10^7\text{ J/kg}_{\text{CH}_4}$, $\Delta h_2 = 1.010 \times 10^7\text{ J/kg}_{\text{CO}}$):
  $$\Delta h_1 = \Delta h_{\text{tot}} - \nu_{1,\text{CO}} \Delta h_2 = 3.236583 \times 10^7\text{ J/kg}_{\text{CH}_4}$$
  $$H_{\text{chem}} = m\left(Y_F \Delta h_{\text{tot}} + Y_{\text{CO}} \Delta h_2\right) \implies \Delta H_{\text{chem}} \equiv -(Q_1 + Q_2)$$
  holding identically for both exothermic oxidation ($Q_2 > 0$) and endothermic $\text{CO}_2$ dissociation ($Q_2 < 0$).

### 2.2 Closed-Form Cancellation-Free Riccati Integrator for Reversible Stage 2
Along the Stage 2 reaction extent $\xi_2 \in [-\xi_{2,\max}^-, +\xi_{2,\max}^+]$ (where $\xi_{2,\max}^+ = \min(Y_{\text{CO}}^0, Y_{\text{O}_2}^0 / s_{2,\text{O}_2})$ and $\xi_{2,\max}^- = Y_{\text{CO}_2}^0 / \nu_{2,\text{CO}_2}$), the fixed-$T$ substep ODE is an autonomous 1D Riccati equation:
$$\frac{d\xi_2}{dt} = a\,\xi_2^2 + b\,\xi_2 + c$$
$$a = k_{2f} s_{2,\text{O}_2} \ge 0, \quad b = -\left[k_{2f}(Y_{\text{O}_2}^0 + s_{2,\text{O}_2} Y_{\text{CO}}^0) + k_{2b}\right] \le 0, \quad c = k_{2f} Y_{\text{CO}}^0 Y_{\text{O}_2}^0 - k_{2b} \frac{Y_{\text{CO}_2}^0}{\nu_{2,\text{CO}_2}}$$
With discriminant $\Delta = b^2 - 4ac \ge 0$, $s = \sqrt{\Delta}$, $q = (-b + s)/2 \ge s \ge 0$, and $E = e^{-s\,\Delta t} \in (0, 1]$, the **exact analytical solution** written in Citardauq cancellation-free form is:
$$\xi_2(\Delta t) = \frac{c\,(1 - E)}{s\,E + q\,(1 - E)}$$
**Key Properties:**
- **Zero catastrophic cancellation:** Both denominator terms $sE \ge 0$ and $q(1 - E) \ge 0$ are non-negative; $1 - E$ uses a 3-term Taylor series for $s\Delta t < 10^{-5}$.
- **Degenerate-safe:** Smoothly handles $a = 0$ (pure reverse dissociation), $c = 0$ (exact equilibrium), $\Delta t \to 0$ ($\xi_2 \to c\,\Delta t$), and $\Delta t \to \infty$ ($\xi_2 \to c/q = \xi_{\text{eq}}$).
- **Unconditional positivity & stiff stability:** $\xi_2(\Delta t)$ stays strictly inside $[-\xi_{2,\max}^-, +\xi_{2,\max}^+]$ for arbitrary $\Delta t > 0$ with zero allocations and zero Newton iterations.

---

## 3. Soot Thermophoresis (Talbot 1980) & Conservative Flux-Limited Upwind SPH

### 3.1 Talbot et al. (1980) Full-Knudsen Thermophoretic Coefficient
With gas mean free path $\lambda_g = (\mu_g / p)\sqrt{\pi R_g T / 2}$ and Knudsen number $\text{Kn} = 2\lambda_g / d_p$:
$$K_{\text{th}}(\text{Kn}) = 2 C_s \frac{(k_g/k_p) + C_t \text{Kn}}{(1 + 3 C_m \text{Kn})(1 + 2 k_g/k_p + 2 C_t \text{Kn})} C_c(\text{Kn}), \quad C_c(\text{Kn}) = 1 + \text{Kn}\left(1.20 + 0.41 e^{-0.88/\text{Kn}}\right)$$
with $C_s = 1.17$, $C_t = 2.18$, $C_m = 1.14$. Asymptotically matches Epstein/Brock in the continuum limit ($\text{Kn} \to 0$) and Waldmann–Schmitt ($K_{\text{th}} \approx 0.5508$) in the free-molecular limit ($\text{Kn} \to \infty$).

### 3.2 Pairwise Skew-Symmetric Flux-Limited Upwind SPH Drift + Wall Fouling
For fluid–fluid neighbor pairs $(i, j)$ with symmetric geometric weight $G_{ij} = \frac{m_i m_j}{\rho_i \rho_j} W'_{ij} \ge 0$, harmonic temperature $T_{ij} = \frac{2 T_i T_j}{T_i + T_j}$, and averaged $K_{\text{th},ij}, \nu_{ij}$:
$$u_{ij} = K_{\text{th},ij} \frac{\nu_{ij}}{T_{ij}}(T_i - T_j)\,G_{ij} = -u_{ji}$$
Let particle $i$'s total outgoing volumetric rate (fluid pairs + cold-wall deposition) be $\Lambda_i = \sum_j \max(u_{ij}, 0) + \sum_w u_{iw}$, and define the per-particle positivity limiter:
$$\phi_i = \min\left(1, \frac{V_i}{\Delta t\,\Lambda_i}\right) \in (0, 1]$$
Then the limited upwind flux:
$$\tilde{F}_{ij} = \phi_i \max(u_{ij}, 0)\,f_{v,i} + \phi_j \min(u_{ij}, 0)\,f_{v,j} \equiv -\tilde{F}_{ji}$$
guarantees:
1. **Exact discrete soot volume conservation:** $\sum_i V_i f_{v,i} + \sum_w V_{\text{foul},w} = \text{const}$ to machine precision.
2. **Unconditional positivity ($f_{v,i}^{n+1} \ge 0$)** for any $\Delta t > 0$ (even $50\times$ CFL), with zero linear solver calls and zero allocations.
3. **Exact isothermal invariance:** $T_i = T_j \implies u_{ij} = 0$ identically.
4. **Cold-wall fouling vs. hot-wall dust-free layer:** Wall deposition rate $u_{iw} \propto \max(0, T_i - T_w) / \max(\delta_{iw}, h_{\min})$ deposits soot strictly on colder walls ($T_w < T_i$) and yields exact `0.0` deposition on hotter walls ($T_w \ge T_i$).
5. **Beer–Lambert Radiative Fouling Feedback:** Deposited thickness $\delta_{\text{foul},w} = V_{\text{foul},w}/A_w$ darkens wall emissivity monotonically via $\varepsilon_{\text{eff}}(\delta) = \varepsilon_{\text{soot}} - (\varepsilon_{\text{soot}} - \varepsilon_0)\,e^{-\kappa_{\text{foul}} \delta}$.

---

## 4. Prototype Verification Results (`cycle132_multistep_comb_thermophoresis_proto.nim`)

Compiled and verified with Nim 2.4.4 across `float64` & `float32`, `--mm:arc` (SSE2 & AVX2 `-march=native`), `--mm:orc` (SSE2), `-ffp-contract=off`, and `-d:nimAllocStats`:

| Gate | Invariant / Metric | `float64` Result | `float32` Result |
| :--- | :--- | :--- | :--- |
| **MSC-1** | Elemental C/H/O & total mass conservation (200 steps stoich $\text{CH}_4$) | `maxElemErr = 2.220e-16` | `maxElemErr = 3.595e-08` |
| **MSC-2a** | Riccati vs 2000-substep RK4 (Fwd $\text{CO}\to\text{CO}_2$, 1850 K) | `err = 2.776e-17` (`Q = +100,158.78 J`) | — |
| **MSC-2a** | Riccati vs 2000-substep RK4 (Rev $\text{CO}_2\to\text{CO}$, 2800 K) | `err = 9.714e-17` (`Q = -1,105,753.95 J`) | — |
| **MSC-2b** | Cold-wall CO quenching (950 K) vs hot-core oxidation (1800 K) | `0.04999` vs `0.002024` | `0.04999` vs `0.002024` |
| **MSC-3** | First-Law sensible + chemical enthalpy conservation (200 steps) | `maxFL = 6.021e-16` | `maxFL = 1.845e-07` |
| **THP-1** | Talbot (1980) $\text{Kn}=10^{-4}$ / $\text{Kn}=10^4$ vs Epstein / Waldmann | `0.10676` / `0.55078` | `0.10676` / `0.55078` |
| **THP-2a** | Closed-slab thermophoretic pileup (60 steps, $dt=0.1\text{ s}$) | `fv[0]=3.773e-05 >> fv[15]=3.794e-06`, `relErr=4.136e-16` | `relErr=1.563e-08` |
| **THP-2b** | Stiff $50\times$-CFL positivity stress ($dt=2.0\text{ s}$) | `minFv=2.099e-07`, `relVolErr=2.068e-16` | `relVolErr=3.632e-08` |
| **THP-3** | Cold-wall fouling (350 K) + hot-wall repulsion (1900 K) + $\varepsilon(10\,\mu\text{m})$ | `foulL=6.003e-10`, `foulR=0.0`, `relVolErr=0.000e+00`, `eps=0.8090` | `relVolErr=1.258e-08`, `eps=0.8090` |
| **ALLOC** | 60-step steady-state heap allocations (ARC & ORC) | `(allocCount: 0, deallocCount: 0)` | `(allocCount: 0, deallocCount: 0)` |
| **DET** | Cross-ISA & Cross-GC hash (`ARC SSE2 == ARC AVX2 == ORC SSE2`) | `0x2543b64bf0a3dc36` | `0x6c4de15ff0648acd` |

---

## 5. References

1. Westbrook, C. K., & Dryer, F. L. (1981). *Simplified Reaction Mechanisms for the Oxidation of Hydrocarbon Fuels in Flames*. Combustion Science and Technology, 27(1–2), 31–43.
2. Dryer, F. L., & Glassman, I. (1973). *High-Temperature Oxidation of CO and CH4*. 14th Symposium (International) on Combustion, 987–1003.
3. Franzelli, B., Riber, E., Gicquel, L. Y. M., & Poinsot, T. (2012). *Large Eddy Simulation of Combustion Instabilities in a Lean Partially Premixed Swirled Flame* (BFER 2-step CH4/air mechanism). Combustion and Flame, 159(2), 621–637.
4. Talbot, L., Cheng, R. K., Schefer, R. W., & Willis, D. R. (1980). *Thermophoresis of Particles in a Heated Boundary Layer*. Journal of Fluid Mechanics, 101(4), 737–758.
5. Waldmann, L., & Schmitt, K. H. (1966). *Thermophoresis and Diffusiophoresis of Aerosols*. In C. N. Davies (Ed.), *Aerosol Science*, Academic Press, 137–162.
