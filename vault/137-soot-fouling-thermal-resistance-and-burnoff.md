# Note 137 — Coupled Soot-Fouling Conductive Thermal Resistance & Hot-Wall Oxidative Burn-Off (Cycle 136, Slot 0 — Build Slice 35 Part A)

**Cycle:** 136 (Slot 0 — Research, Synthesis & Vault Building)  
**Target Build Slice:** Build Slice 35 (Cycles 136–138 research -> Cycle 139 build)  
**Prototype:** `vault/prototypes/cycle136_soot_fouling_thermal_burnoff_proto.nim`

---

## 1. Problem Statement & Motivation

Build Slice 34 (Cycle 135, Note 136) introduced Talbot (1980) full-Knudsen soot thermophoresis (`applySootThermophoresisSubstep`), which accumulates deposited solid soot volume `f.sbFoulVol[b]` on cold static boundary particles ($T_w < T_g$) and synchronizes it to `DynamicRadiativeEnclosure` patches (`syncWallSootFoulingToEnclosure`) to darken spectral wall optics (`evalSootFouledOptics`) via Beer–Lambert attenuation.

Two physical gaps remained (flagged in `136-slice34-build-results.md` §4 and `OPEN_QUESTIONS.md` #0):

1. **Missing conductive fouling insulation ($R''_{\text{foul}} = \delta_s / k_{\text{soot}}$):** Thermophoretic soot cakes are ultra-porous ($\phi_s \approx 0.90\text{--}0.98$) and act as potent thermal insulators. Lance, Sluder, Wang & Storey (2009, SAE 2009-01-1461, ORNL) directly measured diesel EGR cooler soot deposit thermal conductivity at **$k_{\text{soot}} = 0.041\text{ W/(m}\cdot\text{K)}$** (~$1.5\times$ air, **$358\times$ lower** than 304 stainless steel's $14.7\text{ W/(m}\cdot\text{K)}$). Currently `evalRobinWallConductance` ignores `sbFoulVol[b]`.
2. **Monotonic irreversible fouling (no hot-wall oxidative burn-off):** Currently `sbFoulVol[b]` can only grow ($\dot{\delta}_s \ge 0$). When a fouled combustor liner, heat-exchanger tube, or DPF wall heats above $\sim 800\text{--}873\text{ K}$ in an $\text{O}_2$-bearing boundary layer, deposited carbon oxidizes to $\text{CO}/\text{CO}_2$, thinning the cake ($\dot{\delta}_s < 0$), restoring both wall thermal conductance $G_{\text{eff}}$ and spectral wall optics, consuming boundary-layer $\text{O}_2$, and releasing exothermic oxidation heat $\Delta H_{\text{ox}}$ into the fluid.

---

## 2. Analytical Derivation & Literature Synthesis

### 2.1 Porous Soot Cake Thickness & Effective Thermal Conductivity $k_{\text{soot}}(\phi_s, T)$

Because `sbFoulVol[b]` stores deposited *solid* carbon volume $V_{\text{solid}}$ (from gas-phase soot volume fraction $f_v$), the physical porous cake thickness on a boundary patch of area $A_b$ with porosity $\phi_s \in [0, 0.999)$ is:
$$\delta_s = \frac{V_{\text{solid}}}{(1 - \phi_s)\,A_b}, \qquad \rho_{\text{cake}} = (1 - \phi_s)\,\rho_c \quad (\rho_c \approx 1800\text{ kg/m}^3).$$
At $\phi_s = 0$, $\delta_s = V_{\text{solid}}/A_b$ reduces identically to Slice 34's dense-soot thickness.

We support two zero-allocation conductivity models (`SootConductivityKind`):
- **`sfkConstant`:** Direct measured conductivity $k_{\text{soot}} = k_0$ (default **$0.041\text{ W/(m}\cdot\text{K)}$**, Lance et al. 2009).
- **`sfkPorousEffective`:** Gas-continuous Maxwell–Eucken effective medium + solid-skeleton percolation bridge + Rosseland pore radiation:
  $$k_g(T) = k_{g,\text{ref}}\left(\frac{T}{T_{\text{ref}}}\right)^{0.81}, \qquad k_{\text{ME}}(\phi_s, T) = k_g\,\frac{k_c + 2 k_g + 2(1 - \phi_s)(k_c - k_g)}{k_c + 2 k_g - (1 - \phi_s)(k_c - k_g)},$$
  $$k_{\text{eff}}(\phi_s, T) = k_{\text{ME}}(\phi_s, T) + f_{\text{bridge}}(1 - \phi_s) k_c + \frac{16\,\sigma_{\text{SB}} T^3}{3\,\beta_{\text{pore}}}.$$
  With $\phi_s = 0.96, k_c = 1.6\text{ W/(m}\cdot\text{K)}, f_{\text{bridge}} = 0.175, \beta_{\text{pore}} = 10^5\text{ m}^{-1}$, this reproduces the ORNL room-temperature measurement ($0.04059\text{ W/(m}\cdot\text{K)}$ at $300\text{ K}$) while capturing both gas-conduction ($T^{0.81}$) and high-$T$ pore-radiation ($T^3$) rise during $900\text{--}1200\text{ K}$ regeneration.

### 2.2 Cancellation-Free Series Fouling Resistance & Self-Limiting Surface Temperature

Given clean pairwise Robin/Cleary wall conductance $G_{\text{clean}} = \text{evalRobinWallConductance}(k_f, k_w, h_b, A_{\text{eff}}, g_{\text{base}})$ and areal fouling resistance $R''_{\text{foul}} = \delta_s / k_{\text{soot}}$, the series combination is written without dividing by $\delta_s$:
$$G_{\text{eff}} = \frac{G_{\text{clean}}\, A_{\text{eff}}}{A_{\text{eff}} + G_{\text{clean}}\, R''_{\text{foul}}}.$$
**Properties:**
1. **Exact zero-fouling identity:** At $\delta_s = 0$ ($R''_{\text{foul}} = 0$), $G_{\text{eff}} \equiv G_{\text{clean}}$ bit-for-bit (zero regression).
2. **SPD M-matrix preservation:** $0 \le G_{\text{eff}} \le G_{\text{clean}}$ everywhere; strictly non-negative and monotonically decreasing with $\delta_s$, preserving symmetry and diagonal dominance of the implicit thermal PCG matrix $A = C + \Delta t L$.
3. **Exposed soot-cake surface temperature $T_s$ (self-limiting fouling):** From the exact series thermal divider,
   $$T_s = T_w + \operatorname{clamp}\!\left(\frac{G_{\text{eff}}}{A_{\text{eff}}}\, R''_{\text{foul}},\, 0,\, 1\right)(T_g - T_w) \in [\min(T_w, T_g),\, \max(T_w, T_g)].$$
   As $\delta_s$ grows, $T_s$ rises toward $T_g$, naturally reducing the thermophoretic driving gradient $(T_g - T_s)$ and accelerating hot-wall oxidation at $T_s$.

### 2.3 Hot-Wall Oxidative Soot Burn-Off Kinetics & Arthur (1951) $\text{CO}/\text{CO}_2$ Branching

Two kinetic modes (`WallSootOxidationMode`) are combined with Frank-Kamenetskii external $\text{O}_2$ mass-transfer limiting:
1. **`wsoNagleStricklandConstable` (Nagle & Strickland-Constable 1962):** Two-site (A/B) carbon oxidation with verbatim constants ($R = 1.9872\text{ cal/(mol}\cdot\text{K)}$, $p_{\text{O}_2}$ in atm):
   $$k_A = 20\exp(-30000/(R T_s)), \quad k_B = 4.46\times 10^{-3}\exp(-15200/(R T_s)),$$
   $$k_T = 1.51\times 10^5\exp(-97000/(R T_s)), \quad k_Z = 21.3\exp(+4100/(R T_s)),$$
   $$x_A = \frac{k_B p_{\text{O}_2}}{k_B p_{\text{O}_2} + k_T}, \qquad \dot{m}''_{\text{kin}} = 10\, M_{\text{C}} \left[\frac{k_A p_{\text{O}_2}}{1 + k_Z p_{\text{O}_2}}\, x_A + k_B p_{\text{O}_2}(1 - x_A)\right] \;\; [\text{kg}_C/(\text{m}^2\cdot\text{s})].$$
   Captures cold-wall dormancy ($600\text{ K}$), active regeneration ($850\text{--}1200\text{ K}$), and the classic high-$T$ site-A thermal-annealing plateau above $1900\text{ K}$.
2. **`wsoArrhenius` (Stanmore, Brilhac & Gilot 2001; Konstandopoulos et al. 2000):** Global power-law $\dot{m}''_{\text{kin}} = A_{\text{ox}} p_{\text{O}_2}^{n_{\text{O}_2}} \exp(-T_{a,\text{ox}}/T_s)$ (default uncatalyzed diesel soot $E_a = 150\text{ kJ/mol} \Rightarrow T_{a,\text{ox}} = 18{,}040.9\text{ K}$, $n_{\text{O}_2} = 1$).
3. **Frank-Kamenetskii Mass-Transfer Limiting:** $\dot{m}''_{\text{diff}} = k_m \rho_g Y_{\text{O}_2} / \nu_{\text{O}_2}$, $\dot{m}''_{\text{eff}} = (\dot{m}''_{\text{kin}} \dot{m}''_{\text{diff}}) / (\dot{m}''_{\text{kin}} + \dot{m}''_{\text{diff}})$.
4. **Arthur (1951) Primary $\text{CO}/\text{CO}_2$ Branching & Exact IUPAC Stoichiometry:**
   $$\psi(T_s) = \frac{\text{CO}}{\text{CO}_2} = 10^{3.4}\exp\!\left(-\frac{12400}{R_{\text{cal}} T_s}\right), \qquad f_{\text{CO}} = \frac{\psi}{1 + \psi}, \qquad f_{\text{CO}_2} = 1 - f_{\text{CO}},$$
   $$\nu_{\text{O}_2} = \left(1 - \frac{f_{\text{CO}}}{2}\right)\frac{M_{\text{O}_2}}{M_{\text{C}}}, \quad \nu_{\text{CO}} = f_{\text{CO}}\frac{M_{\text{CO}}}{M_{\text{C}}}, \quad \nu_{\text{CO}_2} = f_{\text{CO}_2}\frac{M_{\text{CO}_2}}{M_{\text{C}}},$$
   $$\Delta H_{\text{ox}}(T_s) = f_{\text{CO}}\Delta H_{\text{C}\to\text{CO}} + f_{\text{CO}_2}\Delta H_{\text{C}\to\text{CO}_2},$$
   with $\Delta H_{\text{C}\to\text{CO}} = 9.20198\times 10^6\text{ J/kg}_C$ ($110.525\text{ kJ/mol}$) and $\Delta H_{\text{C}\to\text{CO}_2} = 32.76238\times 10^6\text{ J/kg}_C$ ($393.509\text{ kJ/mol}$), thermochemically consistent with Slice 34's `TwoStepCombustionDef.dh2 = 1.010e7 J/kg_CO`.

### 2.4 Stiffness-Safe Deterministic 2-Pass Parallel SPH Burn-Off Integrator

To guarantee unconditional positivity (`sbFoulVol[b] >= 0`, `yO2[i] >= 0`), exact global C/O/energy conservation, and bitwise `S == T1 == T4 == T8` determinism even when multiple burning wall particles compete for the same fluid particle's $\text{O}_2$ at $100\times$ stiff $\Delta t$:
1. **Pass 1a (per-wall, parallel):** Compute normalized boundary-layer $Y_{\text{O}_2}, \rho_g, M_{\text{O}_2,\text{avail}}$ and exact first-order $\text{O}_2$-depletion-bounded request:
   $$\Delta m_{C,\text{req},b} = \min\!\left(\rho_c V_{\text{solid},b},\; \dot{m}_{C,\text{raw},b}\,\Delta t\,\frac{1 - e^{-\lambda_b \Delta t}}{\lambda_b \Delta t}\right), \qquad \lambda_b = \frac{\nu_{\text{O}_2} \dot{m}_{C,\text{raw},b}}{M_{\text{O}_2,\text{avail},b}},$$
   using cancellation-free `oneMinusExpNegOverX`.
2. **Pass 1b (canonical per-fluid limiter):** Sum requested $\text{O}_2$ draws $D_i = \sum_b \tilde{w}_{ib} \Delta m_{C,\text{req},b} \nu_{\text{O}_2,b}$ and set $\phi_i = \min(1,\; m_i Y_{\text{O}_2,i} / D_i) \in [0, 1]$.
3. **Pass 2 (exact limited update):** Apply $\Delta m_{C,ib} = \tilde{w}_{ib} \Delta m_{C,\text{req},b} \phi_i$ symmetrically to `sbFoulVol[b]`, `yO2[i]`, `coFrac[i]`, `co2Frac[i]`, and `combHeatJ[i]`.

---

## 3. Cartograph Discovery & Audit

- **Departments searched:** `.cartograph/departments/` contains only `woodworking` (no physics/thermal department).
- **Widgets audited in `.cartograph/library/universal/` (read-only; no library files edited):**

| Widget | Current Version | Existing Relevant APIs | Planned Slice 35 Action |
|---|---|---|---|
| `universal-rheology3d-nim` | **v1.15.0** | `evalRobinWallConductance`, `evalSootFouledOptics`, `TwoStepCombustionDef`, `SootThermophoresisDef` | **Upgrade -> v1.16.0:** Add `SootFoulingThermalDef`, `evalSootDepositConductivity`, `evalCakeThicknessFromSolidVol`, `evalFouledRobinWallConductance`, `evalFouledWallSurfaceTemp`, `WallSootOxidationDef`, `evalArthurCoCo2Branching`, `evalWallSootOxidationRate`. |
| `universal-pbf-fluid3d-nim` | **v1.16.0** | `sbFoulVol`, `applySootThermophoresisSubstep`, `coFrac`, `co2Frac`, `combHeatJ`, `fluidStateHash` | **Upgrade -> v1.17.0:** Add default-disabled `wallSootThermal` & `wallSootOxidation` to `PbfConfig`/`FluidPhaseDef`; add zero-alloc 2-pass parallel `applyWallSootBurnOffSubstep`; optional self-limiting $T_s$ in `thWallRate`. |
| `universal-fluid-coupling3d-nim` | **v1.17.0** | 4 Robin wall sites (`evalRobinWallConductance`) in `multiphysics_world.nim`, `syncWallSootFoulingToEnclosure` | **Upgrade -> v1.18.0:** Route static-boundary Robin/conjugate thermal edges through `evalFouledRobinWallConductance` when `wallSootThermal.enabled`; gate `combHeatJ` on `hasActiveWallSootOxidation()`; ensure `syncWallSootFoulingToEnclosure` reflects post-burn-off thinning to 0. |
| `universal-view-factor3d-nim` | **v1.5.0** | `sootFoulThickness`, `lastSootFoulThickness`, dirty-flag optical rebuild | **Reuse unchanged:** Verify in Cycle 138 preflight that thinning `sootFoulThickness -> 0` triggers clean optical rebuild. |
| `universal-acoustic-probe3d-nim` | **v1.0.0** | Far-field Ffowcs Williams–Hawkings / monopole probes | **Audit in Cycle 137 (Slot 1):** Candidate for Slice 35 Part B (bubble-cloud acoustic attenuation & secondary Bjerknes). |

---

## 4. Empirical Prototype Verification Results

Compiled and executed `vault/prototypes/cycle136_soot_fouling_thermal_burnoff_proto.nim` with **Nim 2.4.4** under `-d:release` across `ARC SSE2`, `ARC AVX2`, and `ORC SSE2` for both `float64` and `float32`:

| Suite | Metric | `float64` Measured | `float32` Measured | Status |
|---|---|---|---|---|
| **S1: Conductivity** | `sfkConstant` (ORNL Lance 2009) | `0.04100 W/(m·K)` | `0.04100 W/(m·K)` | PASS |
| **S1: Conductivity** | `sfkPorousEffective` ($\phi_s=0.96$): 300 / 600 / 900 / 1200 K | `0.04059 / 0.06304 / 0.08426 / 0.10559` | `0.04059 / 0.06304 / 0.08426 / 0.10559` | PASS |
| **S1: Conductivity** | Porosity sweep at 300 K ($\phi_s=0.90 / 0.96 / 0.98$) | `0.06256 / 0.04059 / 0.03341` | `0.06256 / 0.04059 / 0.03341` | PASS |
| **S2: Series $R''_{\text{foul}}$** | Bit-exact zero-fouling ($G_{\text{eff}}(0) == G_{\text{clean}}$) | `true` | `true` | PASS |
| **S2: Series $R''_{\text{foul}}$** | Max rel err vs exact 1D composite wall ($50\text{--}500\ \mu\text{m}$) | `2.070e-16` | `6.284e-08` | PASS |
| **S2: Series $R''_{\text{foul}}$** | Max thermal-divider flux identity error | `1.315e-15` | `1.085e-06` | PASS |
| **S2: Series $R''_{\text{foul}}$** | Conductance drop / $T_s$ at $100\ \mu\text{m}$ & $250\ \mu\text{m}$ | `-3.76% (370.69 K)` / `-8.90% (398.97 K)` | `-3.76% (370.69 K)` / `-8.90% (398.97 K)` | PASS |
| **S3: Arthur CO/CO₂** | $f_{\text{CO}}$ at 600 / 800 / 1200 K | `0.0710 / 0.5072 / 0.9327` | `0.0710 / 0.5072 / 0.9327` | PASS |
| **S3: Arthur CO/CO₂** | IUPAC conservation max err (C / O / Mass) | `1.110e-16 / 2.220e-16 / 4.441e-16` | `1.110e-16 / 2.220e-16 / 4.441e-16` | PASS |
| **S4: Kinetics** | NSC $m''_{\text{eff}}$ at 600 / 900 / 1200 / 1600 K ($\text{kg/m}^2\text{s}$) | `4.217e-11 / 5.641e-07 / 6.072e-05 / 6.335e-04` | `4.217e-11 / 5.641e-07 / 6.072e-05 / 6.335e-04` | PASS |
| **S4: Kinetics** | NSC site-A annealing plateau: 1700 / 1950 / 2200 K | `4.052e-03 / 1.207e-02 / 1.219e-02` | `4.052e-03 / 1.207e-02 / 1.219e-02` | PASS |
| **S4: Kinetics** | Arrhenius ($150\text{ kJ/mol}$) at 900 / 1200 K | `4.902e-07 / 6.922e-05` | `4.902e-07 / 6.922e-05` | PASS |
| **S5: 2-Pass SPH** | Stiff $100\times$ ($\Delta t = 10\text{ s}$) rel err (C / O / E) | `0.000e+00 / 0.000e+00 / 0.000e+00` | `7.117e-09 / 8.793e-10 / 1.719e-09` | PASS |
| **S5: Determinism** | `Serial == Parallel == ARC SSE2 == ARC AVX2 == ORC SSE2` | `0x41048e80818d0dd9` (10 s) | `0x8de670738cd65ac1` (10 s) | PASS |
| **S6: Regen Cycle** | Peak foul ($233.86\ \mu\text{m}$) -> 497 s regen at 1150 K | $\delta=0.0000\ \mu\text{m}$, $G/G_{\text{clean}}=1.000000$, $\varepsilon=0.2500$, $Q_{\text{ox}}=1878.550\text{ J}$ | identical | PASS |
| **S7: Alloc Audit** | 2,000 steady-state burn-off steps (ARC & ORC) | `0 B` delta (`4320 -> 4320 B`) | `0 B` delta (`3776 -> 3776 B`) | PASS |

---

## 5. Slice 35 API Design Sketch (Part A)

- **`src/nim_physics/fluid/rheology.nim` (`universal-rheology3d-nim` v1.16.0):**
  - Types: `SootConductivityKind`, `SootFoulingThermalDef[T]`, `WallSootOxidationMode`, `WallSootOxidationDef[T]`, `SootOxBranching`.
  - Pure `func`s: `defaultSootFoulingThermal`, `defaultWallSootOxidation`, `evalSootDepositConductivity`, `evalCakeThicknessFromSolidVol`, `evalFouledRobinWallConductance`, `evalFouledWallSurfaceTemp`, `evalArthurCoCo2Branching`, `evalWallSootOxidationRate`.
- **`src/nim_physics/fluid/pbf_solver.nim` (`universal-pbf-fluid3d-nim` v1.17.0):**
  - Add `wallSootThermal: SootFoulingThermalDef[T]` and `wallSootOxidation: WallSootOxidationDef[T]` (both `enabled: false` by default) to `PbfConfig[T]` and `FluidPhaseDef[T]`.
  - Add lazy scratch buffers (`burnDmReqBuf`, `burnO2DrawBuf`, `burnPhiBuf`) and `applyWallSootBurnOffSubstep(f, dt, useSlab, poolPtr)` called immediately after `applySootThermophoresisSubstep` in all 3 `stepFluid` paths.
- **`src/nim_physics/fluid/multiphysics_world.nim` (`universal-fluid-coupling3d-nim` v1.18.0):**
  - Replace `evalRobinWallConductance` at the static-boundary thermal sites with `evalFouledRobinWallConductance` when `f.hasActiveWallSootThermal()` and `f.sbFoulVol[b] > T(0)` (using boundary particle area $A_b = (\psi_b / \rho_0)^{2/3}$ or `aEff`).
  - Extend `hasCombHeat` gate to include `f.hasActiveWallSootOxidation()`.

---

## 6. Open Questions for Cycle 137 (Slot 1) & Cycle 138 (Slot 2)

1. **Cycle 137 (Slot 1 — Build Slice 35 Part B):** Research and prototype **Bubble-Cloud Acoustic Attenuation (Commander & Prosperetti 1989 / Wood's Law sound-speed dispersion) & Multi-Bubble Secondary Bjerknes Inter-Bubble Coupling** (`OPEN_QUESTIONS.md` #1), auditing `universal-acoustic-probe3d-nim` v1.0.0 and `universal-rheology3d-nim` v1.15.0.
2. **Cycle 138 (Slot 2 — Build Slice 35 Pre-Flight):** Freeze combined Slice 35 spec (Part A fouled-wall thermal resistance + burn-off & Part B bubble-cloud acoustics + secondary Bjerknes), check static-boundary area calibration $A_b$ vs `syncWallSootFoulingToEnclosure` patch area, and verify live `DynamicRadiativeEnclosure` clean-optics restoration on `sootFoulThickness -> 0`.

---

## 7. References

1. **Lance, M. J., Sluder, C. S., Wang, H., & Storey, J. M. E. (2009).** *Direct Measurement of EGR Cooler Deposit Thermal Properties for Improved Understanding of Cooler Fouling.* SAE Technical Paper 2009-01-1461 (Oak Ridge National Laboratory).
2. **Nagle, J., & Strickland-Constable, R. F. (1962).** *Oxidation of Carbon between 1000–2000°C.* Proceedings of the Fifth Conference on Carbon, Vol. 1, pp. 154–164, Pergamon Press.
3. **Stanmore, B. R., Brilhac, J. F., & Gilot, P. (2001).** *The oxidation of soot: a review of experiments, mechanisms and models.* Carbon, 39(15):2247–2268. DOI: `10.1016/S0008-6223(01)00109-9`.
4. **Arthur, J. R. (1951).** *Reactions between carbon and oxygen.* Transactions of the Faraday Society, 47:164–178. DOI: `10.1039/TF9514700164`.
5. **Konstandopoulos, A. G., Kostoglou, M., Skaperdas, E., Papaioannou, E., Zarvalis, D., & Kladopoulou, E. (2000).** *Fundamental Studies of Diesel Particulate Filters: Transient Loading, Regeneration and Aging.* SAE Technical Paper 2000-01-1016.
6. **Bissett, E. J. (1984).** *Mathematical model of the thermal regeneration of a wall-flow monolith diesel particulate filter.* Chemical Engineering Science, 39(7–8):1233–1244.
