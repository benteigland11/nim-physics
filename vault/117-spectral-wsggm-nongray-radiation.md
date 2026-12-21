# Note 117 — Cycle 116 (Slot 0): Spectral / Multi-Band Non-Gray Participating Radiation (WSGGM)

**Date:** 2026-12-21  
**Cycle / Slot:** Cycle 116 (Slot 0 — Build Slice 30 Research Part A)  
**Target Build Slice:** Build Slice 30 (Cycle 119)  
**Live Prototype:** `vault/prototypes/cycle116_wsggm_proto.nim` (compiles against live `src/nim_physics`)

---

## 1. Problem Statement & Motivation

Build Slices 28–29 shipped participating-media gray radiation (3D Amanatides–Woo DDA Beer–Lambert attenuation, singularity-free symmetrized Hottel–Gebhart Cholesky total exchange areas, and flux-limited P1 diffusion inside the monolithic SPD thermal PCG) coupled to 3-phase boiling vapor plumes. However, real $\text{H}_2\text{O}$ steam and $\text{H}_2\text{O}/\text{CO}_2$ combustion gases are strongly **non-gray**: they emit and absorb in discrete vibrational–rotational bands separated by transparent spectral windows ($k = 0$ clear gas).

A single gray absorption coefficient $\kappa_{\text{eff}} = -\frac{1}{L_m}\ln(1-\varepsilon)$ tuned to one mean beam length $L_m$ fails dramatically across multi-scale enclosures:
- In our live prototype (`EXP 3`, Smith et al. 1982 $P_w/P_c = 2$ gas at $P_{wc} = 0.3\text{ atm}$, gray tuned at $L = 1\text{ m}, T = 1400\text{ K}$), evaluating total emissivity at $T = 2000\text{ K}$ produces **31.99% error** at $L = 0.05\text{ m}$, **49.04% error** at $L = 1.0\text{ m}$, **99.13% error** at $L = 2.0\text{ m}$, and **148.29% error** at $L = 5.0\text{ m}$.

To achieve physically accurate multi-path-length non-gray radiation while preserving our zero-allocation, deterministic, strictly SPD monolithic thermal PCG architecture, we formulate a **$J+1$-band Weighted-Sum-of-Gray-Gases Model (WSGGM)** ($J \le 4$ absorbing bands + 1 clear-gas band $k=0$ with $K_0 = 0$).

---

## 2. Literature & Verified Coefficients

### 2.1 Primary Citations
1. **Smith, T. F., Shen, Z. F., & Friedman, J. N. (1982).** *Evaluation of Coefficients for the Weighted Sum of Gray Gases Model.* ASME Journal of Heat Transfer, 104(4), 602–608. (`doi:10.1115/1.3245174`) — Classical $3+1$ WSGGM (3 gray gases + 1 clear gas, cubic temperature polynomials) valid over $T \in [600, 2400]\text{ K}$ and $P_{wc} L \in [0.001, 10]\text{ atm}\cdot\text{m}$ at $1\text{ atm}$ total pressure.
2. **Hottel, H. C., & Sarofim, A. F. (1967).** *Radiative Transfer.* McGraw-Hill. — Original WSGGM concept and band-by-band Hottel zone method.
3. **Modest, M. F. (2013).** *Radiative Heat Transfer* (3rd ed.), Ch. 11 & Ch. 20. Academic Press. — Non-gray WSGGM RTE, P1 band equations, and clear-gas band treatment.
4. **Johansson, R., Andersson, K., Leckner, B., & Thunman, H. (2010).** *Models for gaseous radiative heat transfer applied to oxy-fuel conditions in boilers.* Int. J. Heat Mass Transfer 53, 220–230; **Yin, C. et al. (2010)**; **arXiv:2411.18467v1** (7th U.S. National Combustion Meeting, Paper OT08, Appendix A Table 7 & Appendix B) — Verbatim tabulated Smith et al. (1982) coefficients for all 5 compositions and piecewise-linear interpolation in $RR = P_w / (P_w + P_c) \in [0, 1]$.

### 2.2 Verbatim Smith, Shen & Friedman (1982) Table 7 Coefficients ($J = 3$)
Total gas emissivity:
$$\varepsilon_{\text{WSGG}}(T, P_{wc} L) = \sum_{k=1}^{J} a_k(T)\,\left(1 - e^{-K_k P_{wc} L}\right), \qquad a_k(T) = \sum_{j=0}^{3} b_{k,j}\, T^j, \qquad a_0(T) = 1 - \sum_{k=1}^{J} a_k(T)$$
where $K_k$ has units $[\text{atm}^{-1}\text{ m}^{-1}]$, $P_{wc} = P_w + P_c$ $[\text{atm}]$, and $T$ is clamped to $[600, 2400]\text{ K}$ for weight evaluation (with exact partition-of-unity clamping $a_k \ge 0, \sum_{k=0}^J a_k = 1$).

| Preset (`WsggPresetKind`) | Composition | Band $k$ | $K_k$ [$\text{atm}^{-1}\text{m}^{-1}$] | $b_{k,0}$ | $b_{k,1}$ | $b_{k,2}$ | $b_{k,3}$ |
|---|---|---|---|---|---|---|---|
| `wpkSmithCO2` | Pure $\text{CO}_2$ ($RR=0$) | 1 / 2 / 3 | `0.3966` / `15.64` / `394.3` | `4.334e-2` / `-4.814e-2` / `5.492e-2` | `2.620e-4` / `2.822e-4` / `1.087e-5` | `-1.560e-7` / `-1.794e-7` / `-3.500e-8` | `2.565e-11` / `3.274e-11` / `9.123e-12` |
| `wpkSmithR1` | $P_w/P_c=1$ ($RR=1/2$) | 1 / 2 / 3 | `0.4303` / `7.055` / `178.1` | `5.150e-1` / `7.749e-2` / `1.907e-1` | `-2.303e-4` / `3.399e-4` / `-1.824e-4` | `9.779e-8` / `-2.297e-7` / `5.608e-8` | `-1.494e-11` / `3.770e-11` / `-5.122e-12` |
| `wpkSmithR2` | $P_w/P_c=2$ ($RR=2/3$) | 1 / 2 / 3 | `0.4201` / `6.516` / `131.9` | `6.508e-1` / `-2.504e-2` / `2.718e-1` | `-5.551e-4` / `6.112e-4` / `-3.118e-4` | `3.029e-7` / `-3.882e-7` / `1.221e-7` | `-5.353e-11` / `6.528e-11` / `-1.612e-11` |
| `wpkSmithH2ODilute` | $\text{H}_2\text{O}$ ($P_w \le 0.5\text{ atm}$) | 1 / 2 / 3 | `0.4098` / `6.325` / `120.5` | `5.977e-1` / `5.677e-2` / `1.800e-1` | `-5.119e-4` / `3.333e-4` / `-2.334e-4` | `3.042e-7` / `-1.967e-7` / `1.008e-7` | `-5.564e-11` / `2.718e-11` / `-1.454e-11` |
| `wpkSmithH2O1Atm` | Pure $\text{H}_2\text{O}$ ($1\text{ atm}$) | 1 / 2 / 3 | `0.4496` / `7.113` / `119.7` | `6.324e-1` / `-2.016e-2` / `3.500e-1` | `-8.358e-4` / `7.145e-4` / `-5.040e-4` | `6.135e-7` / `-5.212e-7` / `2.425e-7` | `-1.303e-10` / `9.868e-11` / `-3.888e-11` |

Arbitrary $(P_w, P_c)$ mixtures use piecewise-linear interpolation over $RR = P_w/(P_w+P_c) \in [0, 1]$ across nodes $\{0, 1/2, 2/3, 1\}$ (Appendix B of arXiv:2411.18467v1), seamlessly connecting Slice 29 steam boiling (`wpkSmithH2O1Atm` / `wpkSmithH2ODilute`) and combustion enclosures (`wpkSmithR1` / `wpkSmithR2`).

---

## 3. Architectural Design & Critical Traps Caught

### Trap 1 (Caught & Proven Empirically): Negative Band Emissive Slope $\frac{d E^{(3)}}{dT} < 0$ Breaks Naive SPD PCG!
In non-gray WSGGM, node $p$'s band emissive power is $E^{(k)}(T_p) = a_k(T_p)\,\sigma T_p^4$, and net pairwise radiative flux is:
$$q_{pq}(T_p, T_q) = \sum_{k=0}^{J} W^{(k)}_{pq}\,\left(E^{(k)}(T_p) - E^{(k)}(T_q)\right).$$
Because $W^{(k)}_{pq} = W^{(k)}_{qp} \ge 0$ in every band $k$, **First-Law energy conservation** ($\sum_p Q_p = 0$) and **Second-Law isothermal equilibrium** ($T_p = T_0 \implies Q_p = 0$) hold **identically** even when $a_k(T_p) \neq a_k(T_q)$.

**However**, our audit across $T \in [300, 3000]\text{ K}$ (`EXP 1`) revealed a critical numerical trap: **all five** Smith (1982) presets exhibit **negative $\frac{d E^{(3)}}{dT} < 0$** for strong band $k=3$ inside the valid $[600, 2400]\text{ K}$ window (`-0.62` to `-17.95 W/(m^2 K)` at $T \in [1822, 2374]\text{ K}$), and `wpkSmithH2ODilute`/`wpkSmithH2O1Atm` dip negative in raw $a_3(T)$ at $T > 2400\text{ K}$ (`-5.58e-3` / `-2.93e-2` at $3000\text{ K}$). A naive secant linearization $h^{(k)}_{pq} = (E^{(k)}(T_p) - E^{(k)}(T_q))/(T_p - T_q)$ injects **negative off-diagonal conductances** into the monolithic thermal PCG, destroying SPD!

**Solution — Positive-Majorant Defect-Correction Picard Split (exact same philosophy as Slice 29 Nukiyama transition boiling):**
For each band $k \in \{0, \dots, J\}$ on edge $(p, q)$:
- Compute $h^{(k)}_{pq} = \frac{E^{(k)}(T_p) - E^{(k)}(T_q)}{T_p - T_q}$ (or exact analytic derivative $\sigma(4 a_k T_m^3 + a'_k T_m^4)$ when $|T_p - T_q| \le 10^{-9}\text{ K}$).
- If $h^{(k)}_{pq} \ge 0$: use exact secant $h^{(k),+}_{pq} = h^{(k)}_{pq}$.
- If $h^{(k)}_{pq} < 0$: substitute Positive Majorant $h^{(k),+}_{pq} = \max(0, a_k(T_m)\,h_{\text{gray}}(T_p, T_q)) \ge 0$.
- Collapse all $J+1$ bands into **ONE** effective non-negative symmetric conductance $G^{\text{eff}}_{pq} = \sum_{k=0}^J W^{(k)}_{pq} h^{(k),+}_{pq} \ge 0$ on the LHS (guaranteeing strict SPD!) and **ONE** antisymmetric defect $R^{\text{eff}}_{pq} = q_{pq}(T^{(m)}) - G^{\text{eff}}_{pq}(T^{(m)}_p - T^{(m)}_q) = -R^{\text{eff}}_{qp}$ on the RHS!
- Result: **Zero extra edges in the thermal PCG SpMV**, **strict SPD on every Picard iterate**, **machine-epsilon First Law on every iterate**, and **exact nonlinear WSGGM convergence**.

### Trap 2: Zero-Alloc Single-Pass Multi-Band 3D DDA (`transCur -= segAbs`)
The BVH raycast (`raycastNoAlloc`) and Amanatides–Woo 3D DDA voxel traversal are **100% band-independent**. Storing local partial-pressure sum $P_{wc}(\mathbf{x}) = P_w + P_c$ in `VoxelMediaGrid.kappa` lets a single DDA walk update all $J$ absorbing bands in stack-resident arrays (`array[MaxWsggBands, array[MaxParticipatingZones, float64]]`, 2 KB on stack, 0 heap allocs), while clear band $k=0$ uses the unattenuated vacuum direct exchange matrix directly.
- Replacing per-voxel `exp(-tauCum[b])` with exact algebraic attenuation (`aSeg = absorptanceSafe(K_b * pDs)`; `segAbs = tr * aSeg`; `bandTrans[b] = max(0.0, tr - segAbs)`) eliminates **100% of transcendental `exp()` calls** for optically-thin voxels ($\Delta\tau < 0.25$ uses 12-term Horner polynomial), preserves `maxTele = 6.661e-16` algebraic telescoping, and speeds up 3-band DDA alone by **1.67×** (`29.55 ms` vs `49.47 ms` for 50k rays on $16^3$ grid) — and **~2.5–3.5×** for full BVH+DDA enclosure refreshes!

### Trap 3: Per-Band Flux-Limited P1 Diffusion Prevents 71.7× Super-Blackbody Overshoot
In WSGGM fluid-to-fluid radiative diffusion:
- Clear band $k=0$ ($\kappa_0 = 0$) does **not** diffuse via P1 (handled ballistically by $\overline{SS}^{(0)}$).
- Each absorbing band $k \in \{1, \dots, J\}$ has optical depth $\tau_{k,\text{cell}} = K_k P_{wc} d_{ij}$ spanning **3 orders of magnitude** ($K_1 \approx 0.42$ vs $K_3 \approx 131.9\text{ atm}^{-1}\text{m}^{-1}$).
- Applying Levermore–Pomraning blackbody flux limiting **per band** ($q^{(k)}_{\text{cap}} = A_{ij} |E^{(k)}(T_i) - E^{(k)}(T_j)|$, $q^{(k)}_{\text{lim}} = \text{sign}(q^{(k)}_{\text{raw}})\,\frac{|q^{(k)}_{\text{raw}}| q^{(k)}_{\text{cap}}}{|q^{(k)}_{\text{raw}}| + q^{(k)}_{\text{cap}}}$) prevents weak band $k=1$ from exploding to `192,871.92 W` (`105×` its `1,823.07 W` blackbody band limit) while preserving exact Rosseland diffusion in optically-thick band $k=3$ (`12.83 W` vs `50.91 W` cap), curing a **71.7×** raw gray Rosseland overshoot (`200,588.18 W -> 2,796.66 W`).

---

## 4. Empirical Verification Results (`vault/prototypes/cycle116_wsggm_proto.nim`)

Compiled and run with Nim 2.4.4 (`-d:release -d:nimAllocStats --passC:"-ffp-contract=off"` under both `--mm:arc` SSE2 and `--mm:orc -march=native` AVX2):

| Experiment / Metric | `float64` | `float32` | Target / Status |
|---|---|---|---|
| Smith (1982) 5-preset partition-of-unity $\max |\sum_{k=0}^3 a_k - 1|$ | `2.22e-16` | `2.22e-16` (f64 weights) | Exact |
| 1D Slab 4-band Hottel–Gebhart vs closed-form analytical (`EXP 2`) | `2.22e-16` | — | Exact |
| Extreme non-isothermal Picard (`2200/600/1400 K`, 7 iters) `relFirstLaw` | `1.188e-16` | — | Exact |
| Forced non-monotone band $k=3$ stress (`wpkSmithH2O1Atm @ 2340..2390 K`) | `nonMonoHits=18`, 6 iters, SPD OK, `relFirstLaw=1.158e-16` | `nonMonoHits=18`, 6 iters, SPD OK, `relFirstLaw=1.158e-16` | **Trap cured** |
| Isothermal equilibrium (`1500 K`) flux & defect | `0.000e+00` / `0.000e+00` | `0.000e+00` / `0.000e+00` | Exact |
| 1-pass fast multi-band DDA (50k rays, $16^3$ grid, 3 bands) | `29.55 ms` (`1.67×` vs 3-pass `49.47 ms`), `maxTele=6.661e-16` | `31.01 ms`, `maxTele=6.661e-16` | Exact & fast |
| Steady-state heap allocations (`-d:nimAllocStats`, ARC & ORC) | `(allocCount: 0, deallocCount: 0)` | `(allocCount: 0, deallocCount: 0)` | Zero-alloc |
| Cross-MM / Cross-ISA Determinism (`ARC SSE2 == ORC AVX2`) | `0x6534bb4d3c15cba5` | `0xf2b46af88162cc28` | Bitwise-exact |

---

## 5. Cartograph Audit & Slice 30 Part A Widget Plan

- **Searched `.cartograph/library/`** for `wsggm|spectral|radiation|view|band|gray|scatter|bvh` across all `widget.json` files: no standalone WSGGM/spectral radiation widget exists.
- **No matching Department** in `.cartograph/departments/` (only `woodworking`).
- **Existing validated Nim widgets to upgrade in Build Slice 30 (Cycle 119):**
  1. `universal-rheology3d-nim` (`v1.10.0 -> v1.11.0`): add `WsggPresetKind`, `WsggModel[T]`, `initWsggPreset`, `initWsggGrayExact`, `initWsggSmithInterpolated`, `evalWsggWeights`, `evalWsggWeightDeriv`, `evalWsggBandEmissive`, `evalWsggTotalEmissivity`, `evalWsggEdgeLinearization` (Positive-Majorant SPD split), and `evalWsggFluxLimitedP1Edge`.
  2. `universal-view-factor3d-nim` (`v1.1.0 -> v1.2.0`): add `ddaAccumulateRayMultiBandFast` (zero-alloc single-pass multi-band 3D DDA with algebraic `transCur -= segAbs`) and per-band `DynamicRadiativeEnclosure` storage + `refreshDynamicRadiativeEnclosure` multi-band path (bit-identical fast path when `wsgg.nAbsBands == 0` / gray mode).
  3. `universal-fluid-coupling3d-nim` (`v1.12.0 -> v1.13.0`): add multi-band effective edge aggregation (`gEff`, `defectIJ`) for monolithic thermal PCG.

---

## 6. Proposed Slice 30 Part A Test Gates (`WSGG-1..5`)

- **`WSGG-1` (Smith 1982 Coefficients & Interpolation):** All 5 presets satisfy $a_k \ge 0$, $|\sum_{k=0}^3 a_k - 1| \le 10^{-15}$ across $[300, 3000]\text{ K}$; piecewise-linear $RR$-interpolation matches endpoints exactly.
- **`WSGG-2` (Analytical 1D Multi-Band Hottel–Gebhart & Gray-Limit Reduction):** 4-band slab exchange areas match closed-form $\overline{SS}^{(k)}, \overline{SG}^{(k)}$ to `< 1e-14` (f64) / `< 1e-6` (f32); `initWsggGrayExact(kappa)` reproduces Slice 28 gray enclosure to machine epsilon.
- **`WSGG-3` (Positive-Majorant SPD Picard under Non-Monotone Band $k=3$):** `wpkSmithH2O1Atm` at $2340..2390\text{ K}$ triggers `nonMonoHits > 0`, stays strictly SPD, converges with `relFirstLaw < 1e-14` (f64) / `< 1e-6` (f32), and maintains exact `0.0` isothermal equilibrium.
- **`WSGG-4` (Single-Pass Multi-Band 3D DDA Telescoping & Equivalence):** `ddaAccumulateRayMultiBandFast` matches $J$ independent `ddaAccumulateRay` passes with `maxTele < 1e-14` and `(0, 0)` steady-state allocs.
- **`WSGG-5` (Per-Band Flux-Limited P1 Diffusion):** Prevents weak-band super-blackbody overshoot ($|q^{(k)}| \le q^{(k)}_{\text{cap}}$ for every band $k$) while converging to exact Rosseland diffusion in optically-thick band $k=3$.
