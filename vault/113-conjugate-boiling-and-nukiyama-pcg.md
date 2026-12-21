# 113 — Conjugate Boiling / Evaporation Thermodynamics, Nukiyama Wall Boiling Curve & Monolithic SPD Thermal PCG (Cycle 112, Slot 0)

**Cycle:** 112 (`slot = 0`, Build Slice 29 Research Part A)  
**Date:** 2026-12-21  
**Prototype:** `vault/prototypes/cycle112_conjugate_boiling_proto.nim`  
**Scope:** 3-phase conservative enthalpy (`Solid -> Liquid -> Vapor`), analytical Neumann–Stefan 1D vaporization benchmark, $C^0$-continuous Nukiyama pool boiling curve (Rohsenow nucleate, Zuber CHF, log-linear transition, Berenson Leidenfrost & film boiling + radiation), and monolithic SPD thermal PCG convergence/trap analysis across `float64`/`float32`, ARC/ORC, and SSE2/AVX2.

---

## 1. Cartograph Audit (Departments & Widget Library)

Searched `.cartograph/departments/` and `.cartograph/library/` (`widget.json` + `src/`):
- **Departments:** Only `woodworking` exists; no physics/thermal department.
- **Widgets searched (`boil|evap|vapor|phase|latent|enthalpy|stefan|rohsenow|leidenfrost|bubble|plume|condens|nucleat`):**
  - No dedicated boiling, evaporation, Nukiyama curve, or 3-phase enthalpy widget exists.
  - Closest reusable widgets already in the project's Cartograph lineage:
    - `universal-rheology3d-nim` (`v1.9.0`): houses `ThermalPhaseDef`, `evalEnthalpyState` (2-phase Voller–Prakash solid/liquid), `diffT4Factored`, and participating-media radiation helpers. **Build Slice 29 target (`v1.10.0`):** extend to 3-phase enthalpy (`Solid -> Liquid -> Vapor`) and Nukiyama `WallBoilingDef` / `precomputeBoilingCurve` / `evalWallBoiling`.
    - `universal-pbf-fluid3d-nim` (`v1.11.0`): houses monolithic fluid thermal PCG and PBF buoyancy/density. **Build Slice 29 target (`v1.12.0`):** integrate 3-phase enthalpy state & vapor-plume buoyancy (researched in Cycle 113).
    - `universal-fluid-coupling3d-nim` (`v1.11.0`): houses conjugate fluid-solid thermal edges and monolithic thermal PCG helpers. **Build Slice 29 target (`v1.12.0`):** integrate conjugate Nukiyama wall boiling edges with positive-majorant SPD linearization.
  - All widgets are pure Nim (`T: SomeFloat`), so zero language-support gaps exist.

---

## 2. Three-Phase Conservative Enthalpy (`Solid -> Liquid -> Vapor`)

We extend the existing Voller & Prakash (1987) piecewise-linear enthalpy formulation in `src/nim_physics/fluid/rheology.nim` from 2-phase (solid/liquid) to **3-phase** (`Solid -> Liquid -> Vapor`) with exact backward compatibility when `latentHeatVap == 0`:

Given liquid specific heat $c_{p,\ell}$, vapor specific heat $c_{p,v}$, fusion latent heat $L_{\text{fus}}$ on $[T_s, T_\ell]$, and vaporization latent heat $L_{\text{vap}}$ over a regularized saturation band $[T_{\text{sat}}, T_{\text{sat}} + \Delta T_{\text{boil}}]$ ($\Delta T_{\text{boil}} > 0$, typically $0.5\text{–}2.0\text{ K}$):

$$H_{\text{sat},\ell} = c_{p,\ell} T_{\text{sat}} + L_{\text{fus}}, \qquad c_{\text{eff,boil}} = \frac{c_{p,\ell} + c_{p,v}}{2} + \frac{L_{\text{vap}}}{\Delta T_{\text{boil}}}, \qquad H_{\text{sat},v} = H_{\text{sat},\ell} + c_{\text{eff,boil}} \Delta T_{\text{boil}}.$$

Then $H \mapsto (T, f_\ell, f_v, dH/dT)$ is piecewise-linear, $C^0$ continuous, and **strictly monotone ($dH/dT > 0$ everywhere)**:
- $H \le H_{\text{sat},\ell}$: exact existing 2-phase solid/liquid law ($f_v = 0$).
- $H_{\text{sat},\ell} < H < H_{\text{sat},v}$: $f_v = \frac{H - H_{\text{sat},\ell}}{H_{\text{sat},v} - H_{\text{sat},\ell}} \in (0, 1)$, $f_\ell = 1 - f_v$, $T = T_{\text{sat}} + f_v \Delta T_{\text{boil}}$, $dH/dT = c_{\text{eff,boil}}$.
- $H \ge H_{\text{sat},v}$: $f_v = 1$, $f_\ell = 0$, $T = T_{\text{sat}} + \Delta T_{\text{boil}} + (H - H_{\text{sat},v}) / c_{p,v}$, $dH/dT = c_{p,v}$.

**Verified Bijection Error** (`T in [250 K, 700 K]` spanning solid, fusion mushy zone, liquid, boiling band, and superheated vapor):
- `float64`: `maxErr = 2.274e-13 K`
- `float32`: `maxErr = 6.104e-06 K`

### 2.1 Analytical Benchmark: 1D Neumann–Stefan Vaporization Front

For a semi-infinite saturated liquid at $T_{\text{sat}} = 373.15\text{ K}$ heated by a constant-temperature wall at $T_w = 573.15\text{ K}$ ($\rho_v = 1.0$, $c_{p,v} = 2000$, $k_v = 0.05$, $L_{\text{vap}} = 2.0\times 10^5$, $\text{Ja} = \frac{c_{p,v}(T_w - T_{\text{sat}})}{L_{\text{vap}}} = 2.0$), the exact similarity vaporization front thickness (Carslaw & Jaeger 1959) is:

$$\delta(t) = 2\lambda \sqrt{\alpha_v t}, \qquad \lambda e^{\lambda^2} \operatorname{erf}(\lambda) = \frac{\text{Ja}}{\sqrt{\pi}} \implies \lambda = 0.800601, \quad \delta_{\text{exact}}(2.0\text{ s}) = 11.3222\text{ mm}.$$

Measured against our conservative 3-phase enthalpy finite-volume chain (`nSteps = 400`, `L_dom = 0.04 m`):

| Grid $N$ | $\delta_{\text{num}}$ (mm) | Rel. Error (`f64`) | Rel. Error (`f32`) | First-Law (`f64`) | First-Law (`f32`) |
|---:|---:|---:|---:|---:|---:|
| 40 | 11.2922 | `0.265%` | `0.265%` | `2.119e-16` | `4.465e-08` |
| 80 | 11.3218 | `0.003%` | `0.004%` | `8.467e-16` | `4.829e-07` |
| 160 | 11.3221 | **`0.001%`** | **`0.001%`** | **`8.465e-16`** | **`1.447e-07`** |

---

## 3. $C^0$-Continuous Nukiyama Pool Boiling Curve

For a heated rigid or soft wall at $T_w$ in contact with fluid with saturation temperature $T_{\text{sat}}$, let $\Delta T_e = T_w - T_{\text{sat}}$. All landmark constants are precomputed in `float64` (preventing `float32` intermediate overflow/underflow on $\mu_\ell^3, L_{\text{vap}}^2, \sigma^{1/4}$) via `precomputeBoilingCurve`:

1. **Subcooled / Single-Phase ($\Delta T_e \le 0$):** $q''_{\text{boil}} = 0$ (existing Cleary–Monaghan conduction + Robin convection handles single-phase heat transfer).
2. **Nucleate Boiling ($0 < \Delta T_e \le \Delta T_{\text{CHF}}$) — Rohsenow (1952):**
   $$q''_{\text{nuc}}(\Delta T_e) = K_{\text{nuc}} \, \Delta T_e^3, \qquad K_{\text{nuc}} = \mu_\ell L_{\text{vap}} \left[\frac{g(\rho_\ell - \rho_v)}{\sigma}\right]^{1/2} \left(\frac{c_{p,\ell}}{C_{sf} L_{\text{vap}} \operatorname{Pr}_\ell^n}\right)^3.$$
3. **Critical Heat Flux (CHF) — Zuber (1959):**
   $$q''_{\text{CHF}} = C_{\text{Zuber}} L_{\text{vap}} \rho_v \left[\frac{\sigma g (\rho_\ell - \rho_v)}{\rho_v^2}\right]^{1/4}, \qquad \Delta T_{\text{CHF}} = \left(\frac{q''_{\text{CHF}}}{K_{\text{nuc}}}\right)^{1/3},$$
   with default $C_{\text{Zuber}} = \pi/24 \approx 0.1309$. Exact inversion guarantees $C^0$ continuity at CHF.
4. **Minimum Film Boiling (Leidenfrost) — Zuber (1959) / Berenson (1961):**
   $$q''_{\min} = 0.09 \, L_{\text{vap}} \rho_v \left[\frac{\sigma g(\rho_\ell - \rho_v)}{(\rho_\ell + \rho_v)^2}\right]^{1/4}, \qquad \Delta T_{\text{Leid}} = 0.127 \frac{\rho_v L_{\text{vap}}}{k_v} \left[\frac{g(\rho_\ell - \rho_v)}{\rho_\ell + \rho_v}\right]^{2/3} \left[\frac{\sigma}{g(\rho_\ell - \rho_v)}\right]^{1/2} \left[\frac{\mu_v}{g(\rho_\ell - \rho_v)}\right]^{1/3}.$$
5. **Transition Boiling ($\Delta T_{\text{CHF}} < \Delta T_e < \Delta T_{\text{Leid}}$):** Standard RELAP5/TRACE log-linear interpolation:
   $$q''_{\text{trans}}(\Delta T_e) = q''_{\text{CHF}} \left(\frac{\Delta T_e}{\Delta T_{\text{CHF}}}\right)^m, \qquad m = \frac{\ln(q''_{\min}/q''_{\text{CHF}})}{\ln(\Delta T_{\text{Leid}}/\Delta T_{\text{CHF}})} < 0, \qquad \frac{\partial q''_{\text{trans}}}{\partial T_w} = \frac{m \, q''_{\text{trans}}}{\Delta T_e} < 0.$$
   Precomputing `transExp = m` eliminates `ln()` from the inner hot loop.
6. **Film Boiling ($\Delta T_e \ge \Delta T_{\text{Leid}}$) — Berenson (1961) + Radiative Film Enhancement:**
   Anchored at $q''_{\min}$ at $\Delta T_{\text{Leid}}$ with Berenson's $(\Delta T_e)^{3/4} (L_{\text{vap}} + 0.5 c_{p,v}\Delta T_e)^{1/4}$ scaling plus smoothly ramped radiative flux $\varepsilon_{\text{eff}}\sigma(T_w^4 - T_{\text{sat}}^4)$ evaluated via `diffT4Factored`.

**Verified Water @ 1 atm Landmarks ($T_{\text{sat}} = 373.15\text{ K}$, polished copper $C_{sf} = 0.013, n = 1.0$):**
- $q''_{\text{CHF}} = 1.1078\text{ MW/m}^2$ at $\Delta T_{\text{CHF}} = 19.89\text{ K}$ (textbook: $\sim 1.1\text{ MW/m}^2$ at $\sim 20\text{ K}$)
- $q''_{\min} = 19.016\text{ kW/m}^2$ at $\Delta T_{\text{Leid}} = 85.53\text{ K}$ (textbook: $\sim 19\text{ kW/m}^2$ at $\sim 85\text{–}120\text{ K}$)
- $C^0$ boundary jumps: `1.069e-08` (CHF) and `2.093e-08` (Leidenfrost) in `f64` (`9.704e-06` / `2.147e-05` in `f32`).

---

## 4. Monolithic SPD Thermal PCG Traps & Cures (Empirically Verified)

Stress-tested on a thin heated copper foil ($C_{\text{wall}} = 1.925\text{ J/K}$, $A = 0.01\text{ m}^2$, $\Delta t = 0.02\text{ s}$) quenching from $600\text{ K} \to 373.15\text{ K}$ across **all Nukiyama regimes** (`ThinFoilQuench`, where transition-boiling negative stiffness $A|\partial q''/\partial T_w| \approx 470\text{ W/K} \gg C_{\text{wall}}/\Delta t = 96.25\text{ W/K}$) and a near-CHF nucleate shock (`StiffNucleate`, $T_{w,0} = 392\text{ K}$, $A \partial q''/\partial T_w \approx 1650\text{ W/K}$):

| Case & Mode | `f64` OK | `f64` SPD Brk | `f64` Max Pic | `f64` Max Res | `f64` 1st Law | `f32` Max Pic | `f32` Max Res | `f32` 1st Law |
|---|:---:|:---:|---:|---:|---:|---:|---:|---:|
| `ThinFoilQuench` — **Naive Tangent** (`dq/dT`) | **FAIL** | **YES** | 7 (abort) | — | `3.45e-16` | 4 (abort) | — | `1.83e-08` |
| `ThinFoilQuench` — **Positive Secant** (`q/dT`) | **FAIL** | no | 50 (div) | `1.67e+01` | `3.45e-16` | 50 (div) | `1.41e+01` | `6.85e-07` |
| `ThinFoilQuench` — **Positive Majorant** (`max(h_sec, |dq/dT|)`) | **PASS** | **no** | 45 | **`9.57e-13`** | **`4.60e-16`** | 50 | **`1.56e-05`** | **`8.77e-07`** |
| `StiffNucleate` — **Positive Secant** (`q/dT`) | **FAIL** | no | 50 (div) | `7.12e+00` | — (overshoots $T_w < T_{\text{sat}}$!) | 50 (div) | `7.12e+00` | — |
| `StiffNucleate` — **Positive Majorant** (`max(h_sec, |dq/dT|)`) | **PASS** | **no** | **7** | **`8.83e-13`** | **`3.46e-16`** | **6** | **`9.96e-06`** | **`2.91e-07`** |

### Key Traps Caught & Resolved
1. **Trap 1 (Negative-Slope Transition Boiling Destroys SPD):** Using raw $\partial q''/\partial T_w < 0$ makes the wall diagonal negative when $A|\partial q''/\partial T_w| > C_{\text{wall}}/\Delta t$, crashing CG immediately.
2. **Trap 2 (Positive Secant Overshoots Cubic Nucleate Boiling):** Because Rohsenow scales as $\Delta T_e^3$, $h_{\text{sec}} = \frac{1}{3} \frac{\partial q''}{\partial T_w}$; secant Newton-Picard overshoots by $3\times$, oscillates indefinitely (`res = 7.12`), and drives $T_w = 369.96\text{ K} < T_{\text{sat}}$ (unphysical).
3. **Cure (Positive Majorant $G_{\text{maj}} = A \max(h_{\text{sec}}, |\partial q''/\partial T_w|)$ + Conservative Flux Commit):** Strictly preserves SPD-ness everywhere, converges in **6–7 iterations** on stiff nucleate shocks, achieves **exact machine-precision First-Law conservation** (`4.60e-16` f64 / `8.77e-07` f32), **zero steady-state allocations** (`(0, 0)` over 249 steps in ARC/ORC), and **bitwise-exact determinism** across `ARC+SSE2 == ORC+AVX2` (`0x7e46ad9fe35ddcc6` f64, `0xee2f964eb40eed05` f32).
4. **Trap 3 (`float32` Enthalpy Subtraction Cancellation & Burnout Time-Scale):**
   - Subtracting `hIter - H` where $H \sim 1.57\times 10^6\text{ J/kg}$ loses 4–5 digits in `f32`; tracking incremental `dH[i]` (`dH[i] += cEff[i] * x[i]`, evaluating `evalEnthalpyState3(tp, H[i] + dH[i])`) cuts `f32` residual nearly in half (`2.77e-05 -> 1.56e-05`) with identical hash.
   - Across the negative-slope CHF cliff when $A|\partial q''/\partial T_w| > C_{\text{wall}}/\Delta t$, implicit Euler has non-monotone equilibria (physical boiling hysteresis), raising Picard count to 45–50; Cycle 113/114 will pair `blPositiveMajorant` with an optional boiling thermal CFL guard $\Delta t_{\text{boil}} \le \theta_{\text{boil}} C_{\text{wall}} / (A \max(h_{\text{sec}}, |\partial q''/\partial T_w|))$.

---

## 5. References

1. Rohsenow, W. M. (1952). *A method of correlating heat-transfer data for surface boiling of liquids*. Trans. ASME, 74, 969–976.
2. Zuber, N. (1959). *Hydrodynamic aspects of boiling heat transfer*. AECU-4439, U.S. Atomic Energy Commission.
3. Berenson, P. J. (1961). *Film-boiling heat transfer from a horizontal surface*. J. Heat Transfer, 83(3), 351–356.
4. Bromley, L. A. (1950). *Heat transfer in stable film boiling*. Chem. Eng. Prog., 46(5), 221–227.
5. Voller, V. R., & Prakash, C. (1987). *A fixed grid numerical modelling methodology for convection-diffusion mushy region phase-change problems*. Int. J. Heat Mass Transfer, 30(8), 1709–1719.
6. Carslaw, H. S., & Jaeger, J. C. (1959). *Conduction of Heat in Solids* (2nd ed.). Oxford University Press (Neumann–Stefan similarity solution).
