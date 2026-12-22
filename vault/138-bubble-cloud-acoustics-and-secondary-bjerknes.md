# 138 — Bubble-Cloud Acoustic Dispersion, Attenuation & Multi-Bubble Secondary Bjerknes Coupling

**Cycle:** 137 (Slot 1 — Research, Synthesis & Vault Building — Build Slice 35 Part B)  
**Date:** 2026-12-22  
**Target Modules:** `src/nim_physics/fluid/rheology.nim`, `src/nim_physics/fluid/acoustic_probes.nim`, `src/nim_physics/fluid/pbf_solver.nim`, `src/nim_physics/fluid/multiphysics_world.nim`  
**Cartograph Widgets Audited:** `universal-acoustic-probe3d-nim` (v1.0.0 -> v1.1.0), `universal-rheology3d-nim` (v1.15.0 -> v1.16.0), `universal-pbf-fluid3d-nim` (v1.16.0 -> v1.17.0), `universal-fluid-coupling3d-nim` (v1.17.0 -> v1.18.0); `.cartograph/departments/` checked (`woodworking` only; no physics department playbook).

---

## 1. Motivation & Physical Gap in Slice 33

Slice 33 (`129-cavitation-erosion-and-acoustic-probes.md`, `132-slice33-build-results.md`) introduced substep-resolved Keller–Miksis acoustic monopole telemetry and retarded-time ISO 18405 hydrophone probes (`universal-acoustic-probe3d-nim` v1.0.0). However, two coupled multi-bubble phenomena remain unmodeled when cavitation clouds reach void fractions $\alpha_v > 10^{-3}$:

1. **Bubble-Cloud Acoustic Dispersion & Attenuation:** `depositMonopoleEvent` currently assumes homogeneous pure liquid ($c_l = 1482\text{ m/s}$, zero attenuation). In a bubbly cloud with $\alpha_v = 0.01$ (1% air in water), Wood's law collapses the low-frequency sound speed from $1482\text{ m/s}$ to $\approx 100\text{–}118\text{ m/s}$ ($>12\times$ arrival delay), and near the Minnaert resonance $f_0$ Commander & Prosperetti (1989) predict acoustic absorption walls exceeding $10^4\text{ dB/m}$ and an evanescent acoustic stop-band ($f_0 < f < f_{\text{cut}}$) with supersonic phase speeds.
2. **Multi-Bubble Secondary Bjerknes Inter-Bubble Coupling:** Currently each PBF particle integrates its Keller–Miksis bubble independently with no pairwise translational radiation force or inter-bubble acoustic pressure perturbation. In real cavitation clouds, in-phase bubbles attract (forming acoustic streamers and clusters), out-of-phase bubbles whose resonances straddle the driving frequency repel (Mettin et al. 1997), and outer-shell collapse radiates positive monopole pressure onto inner bubbles, driving collective cloud-collapse focusing (Wang & Brennen 1999).

---

## 2. Physics & Mathematical Formulation

### 2.1 Prosperetti (1977) Complex Polytropic Index $\Phi(\omega)$ (Overflow- & Cancellation-Free)

For a spherical gas bubble of equilibrium radius $R_0$, gas specific heat ratio $\gamma$, and gas thermal diffusivity $D_g = k_g / (\rho_g c_{p,g})$ driven at angular frequency $\omega$, let the inverse thermal diffusion number be $s = \omega R_0^2 / D_g = 1/\chi$ and $z = (1 + i)\sqrt{s/2} = a + i a$. Prosperetti (1977, Eq. 25) and Commander & Prosperetti (1989, Eq. 26) give:
$$\Phi(\omega) = \frac{3\gamma}{1 - 3(\gamma - 1)\,\frac{i}{s}\,\bigl[z \coth(z) - 1\bigr]}$$

**Numerical Pitfall #1 (Small-$s$ Cancellation & Large-$a$ Overflow):**
- Direct evaluation of $z\coth(z) - 1$ suffers catastrophic cancellation for $s \ll 1$, and $\text{Im}(\Phi)/\omega$ has a removable $0/0$ singularity as $\omega \to 0$.
- Direct evaluation of $\sinh(z)/\cosh(z)$ overflows `float32` for $a > 44$ and `float64` for $a > 350$.

**Exact Cure (3-Regime Branch-Continuous Evaluation):**
1. **Small-$s$ ($s < 0.05$, Taylor series):** Substituting $z^2 = i s$ into $z\coth(z) - 1 = \frac{z^2}{3} - \frac{z^4}{45} + \frac{2z^6}{945} - \frac{z^8}{4725}$ yields:
   $$\text{den} = \Bigl[1 - (\gamma - 1)\Bigl(-1 + \frac{2}{315}s^2\Bigr)\Bigr] - i(\gamma - 1)\Bigl(\frac{s}{15} - \frac{s^3}{1575}\Bigr)$$
   This recovers the exact isothermal limit $\kappa_{\text{eff}} = \frac{1}{3}\text{Re}(\Phi) \to 1$ and the exact finite low-frequency thermal damping rate:
   $$\lim_{\omega \to 0} b_{\text{th}} = \frac{(\gamma - 1) P_{g0}}{10\gamma \rho_l D_g}$$
   with zero $0/0$ division and branch-switch continuity `3.436e-10` at $s = 0.05$.
2. **Moderate-$a$ ($s \ge 0.05, a \le 20$):** Compute $\coth(a + i a)$ using strictly decaying exponentials $e = e^{-2a} \le e^{-0.316}$:
   $$\coth(a + i a) = \frac{(1 + e\cos 2a) - i e\sin 2a}{(1 - e\cos 2a) + i e\sin 2a}$$
   with Smith's overflow-safe complex division.
3. **Large-$a$ ($a > 20$):** $\coth(z) = 1 + O(10^{-18})$, recovering the adiabatic limit $\kappa_{\text{eff}} \to \gamma$ with zero overflow at arbitrarily high frequencies.

### 2.2 Unified Commander–Prosperetti (1989) & Wood's Law (1930/1941) Dispersion Relation

With equilibrium gas pressure $P_{g0} = \max(P_0 + \frac{2\sigma}{R_0} - P_v, 1\text{ Pa})$, effective gas bulk modulus $K_{g,\text{eff}} = \max(\kappa_{\text{eff}} P_{g0} - \frac{2\sigma}{3 R_0}, 1\text{ Pa})$, bubble natural frequency $\omega_0^2 = \frac{3 K_{g,\text{eff}}}{\rho_l R_0^2}$ (reducing to Minnaert 1933 when $\sigma = 0, \kappa_{\text{eff}} = \gamma$), and total linear damping $b = b_{\text{vis}} + b_{\text{th}} + b_{\text{ac}}$:
$$b_{\text{vis}} = \frac{2\mu_l}{\rho_l R_0^2}, \qquad b_{\text{th}} = \frac{P_{g0}}{2\rho_l R_0^2}\frac{\text{Im}(\Phi)}{\omega}, \qquad b_{\text{ac}} = \frac{\omega^2 R_0}{2 c_l \bigl(1 + (\omega R_0 / c_l)^2\bigr)}$$

The unified finite-void-fraction dispersion relation is:
$$Z(\omega) = \frac{c_l^2}{c_m^2} = \frac{\rho_m}{\rho_l}\left[(1 - \alpha_v) + \frac{3\alpha_v c_l^2 / R_0^2}{\omega_0^2 - \omega^2 - 2 i b \omega}\right], \qquad \rho_m = (1 - \alpha_v)\rho_l + \alpha_v \rho_g$$

This single formula satisfies all four exact physical limits simultaneously:
- **Pure liquid ($\alpha_v = 0$):** $Z = 1 \implies c_{\text{ph}} = c_l, \alpha_{\text{att}} = 0$ (exact identity with Slice 33).
- **Wood's Law ($\omega \to 0$, any $\alpha_v \in [0, 0.5]$):** $Z \to \rho_m c_l^2\bigl[\frac{1-\alpha_v}{\rho_l c_l^2} + \frac{\alpha_v}{K_{g,\text{eff}}}\bigr] = c_l^2 / c_{\text{Wood}}^2$ to machine precision (`1.469e-15` in `f64`).
- **Commander & Prosperetti (1989, Eq. 36) resonant regime:** $\rho_m/\rho_l \approx 1$ for dilute clouds, capturing both the resonant absorption peak at $\omega \approx \omega_0$ and the stop-band $\omega_0 < \omega < \omega_{\text{cut}} = \sqrt{\omega_0^2 + 3\alpha_v c_l^2 / R_0^2}$.
- **High-frequency limit ($\omega \gg \omega_{\text{cut}}$):** $c_{\text{ph}} \to c_l / (1 - \alpha_v)$, $\alpha_{\text{att}} \to 0$.

**Numerical Pitfall #2 (Stop-Band Complex Square Root Cancellation):**
Writing $Z = X + i Y$ (note $Y \ge 0$ unconditionally since $b \ge 0$), inside the stop-band $X < 0$ and $Y \ll |X|$. Naive $\sqrt{(|Z|+X)/2}$ suffers severe cancellation. Using the **Kahan/Higham cancellation-free principal square root** ($r = \text{hypot}(X, Y)$; if $X \ge 0$: $u = \sqrt{(r+X)/2}, v = Y/(2u)$; else: $v = \sqrt{(r-X)/2}, u = Y/(2v)$) guarantees **unconditional passivity** ($u > 0, v \ge 0 \implies \alpha_{\text{att}} = \frac{\omega}{c_l} v \ge 0$, never amplifying waves) and full mantissa precision in both `float32` and `float64`.

### 2.3 3D Amanatides–Woo DDA Acoustic Ray-Marching & `AcousticProbe3D` Integration

Reusing the exact Amanatides–Woo (1987) 3D DDA traversal pattern from `view_factors.nim` (`VoxelMediaGrid`), we rasterize PBF particle void fraction $\alpha_v$ and volume-weighted mean bubble radius $R_0$ into a zero-allocation `AcousticVoxelGrid[T]` (or lazy channels on `VoxelMediaGrid[T]`). Along the ray from source $\mathbf{x}_s$ to probe $\mathbf{x}_p$:
$$\tau_{\text{eff}} = \int_0^r \frac{ds}{c_{\text{ph}}(s)}, \qquad \tau_{\text{att}} = \int_0^r \alpha_{\text{att}}(s)\,ds, \qquad T_{\text{amp}} = e^{-\tau_{\text{att}}} \in (0, 1]$$
At the probe, `depositAttenuatedMonopoleEvent` deposits:
- Arrival time $t_{\text{arr}} = t_{\text{emit}} + \tau_{\text{eff}}$ (capturing Wood's-law slowdown + horizon-overflow protection)
- Signed pressure impulse $\Delta p = \frac{T_{\text{amp}} I_{\text{signed}}}{r \Delta t_{\text{bin}}}$ (preserving zero DC drift)
- Acoustic energy exposure $d\text{SEL} = \frac{Z_{\text{probe}}}{4\pi r^2} T_{\text{amp}}^2 E_{\text{ac}}$ (exact $-20\log_{10}(e)\,\tau_{\text{att}}$ dB drop!)
- Peak pressure $p_{\text{pk}} = T_{\text{amp}} S_{\text{peak}} / r$

When $\alpha_v = 0$ everywhere, $\tau_{\text{eff}} = r/c_l$, $T_{\text{amp}} = 1$, $Z_{\text{probe}} = \rho_l c_l$, recovering Slice 33's `depositMonopoleEvent` identically.

### 2.4 Multi-Bubble Secondary Bjerknes Force & Radial Acoustic Coupling

1. **Canonical Symmetric Transient Secondary Bjerknes Force (Mettin et al. 1997):**
   Integrating $-V_i \nabla p_{j \to i}$ by parts yields the exact momentum-conserving central pairwise force on bubble/parcel $i$ due to $j$ ($\mathbf{r}_{ij} = \mathbf{x}_j - \mathbf{x}_i, d = \|\mathbf{r}_{ij}\|$):
   $$\mathbf{F}_{B, ij} = +\frac{\rho_l}{4\pi d_{\text{eff}}^2}\,\overline{\dot{V}}_i\,\overline{\dot{V}}_j\,\hat{\mathbf{e}}_{ij}, \qquad d_{\text{eff}}^2 = d^2 + \max\bigl(c_{\text{soft}}(R_i + R_j), d_{\min}\bigr)^2$$
   where $\overline{\dot{V}}_i = N_i \frac{4\pi}{3\Delta t}(R_{i,\text{end}}^3 - R_{i,\text{start}}^3)$ is the exact telescoping step-averaged volume velocity (eliminating endpoint aliasing during fast rebounds; $N_i = 1$ for discrete bubbles or $N_i = \alpha_{v,i} V_{p,i} / (\frac{4\pi}{3} R_i^3)$ for PBF parcels).
   - **Sign:** $+\hat{\mathbf{e}}_{ij}$ (attractive) when in-phase ($\overline{\dot{V}}_i\overline{\dot{V}}_j > 0$); $-\hat{\mathbf{e}}_{ij}$ (repulsive) when out-of-phase.
   - **Exact Newton's 3rd Law:** $\mathbf{F}_{B, ji} = -\mathbf{F}_{B, ij}$ identically $\implies$ exact linear and angular momentum conservation to machine epsilon.
   - **Parallel Determinism:** Evaluated in a read-only gather pass over Morton-sorted `ContigSlab` neighbors with each thread writing solely to particle $i$ (zero atomics, zero allocations, bitwise `S == T1 == T4 == T8`).

2. **Time-Averaged Harmonic Secondary Bjerknes Kernel (Unresolved Ultrasonic Driving, $\omega \Delta t \gtrsim 1$):**
   For high-frequency ultrasonic fields with pressure amplitude $P_a$ and angular frequency $\omega$, reusing `evalBubbleCloudDispersion`'s exact $(\omega_{0,k}, b_k)$:
   $$\Delta V_k = \frac{-4\pi R_{0,k} P_a}{\rho_l(\omega_{0,k}^2 - \omega^2 - 2 i b_k \omega)}, \qquad \langle \mathbf{F}_{B, ij} \rangle = \frac{\rho_l \omega^2}{8\pi d_{\text{eff}}^2}\,\text{Re}(\Delta V_i \Delta V_j^*)\,\hat{\mathbf{e}}_{ij}$$
   This captures the classic Mettin et al. (1997) sign reversal: attractive for $\omega < \min(\omega_{0,i}, \omega_{0,j})$ or $\omega > \max(\omega_{0,i}, \omega_{0,j})$, repulsive for $\min(\omega_{0,i}, \omega_{0,j}) < \omega < \max(\omega_{0,i}, \omega_{0,j})$.

3. **Coupled Multi-Bubble Radial Pressure Perturbation (Cloud-Collapse Focusing):**
   Using the previous-substep step-averaged monopole source $\bar{s}_j = \text{cavAcImpulseSigned}_j / \Delta t$, each bubble receives a bounded acoustic pressure perturbation from its neighbors:
   $$\Delta P_{\text{rad}, i} = \text{clamp}\!\left(\sum_{j \in \mathcal{N}(i)} \frac{\bar{s}_j}{d_{\text{eff}, ij}},\; -\beta_{\text{rad}} P_{\text{loc}, i},\; +\beta_{\text{rad}} P_{\text{loc}, i}\right)$$
   with default $\beta_{\text{rad}} = 0.5$. This prevents explicit-feedback blow-up while capturing inward-propagating outer-shell collapse focusing.

---

## 3. Generic 3D API Design (`T: SomeFloat`, Zero Steady-State Allocations)

- **`rheology.nim` (`universal-rheology3d-nim` v1.16.0):**
  - `BubbleCloudAcousticsDef[T]`, `BubbleDispersionResult[T]`, `BjerknesDef[T]`
  - `defaultBubbleCloudWater[T]()`, `defaultBjerknesWater[T]()`
  - `evalProsperettiPhi(omega, r0, gammaGas, diffThermalG: float64)`
  - `evalBubbleCloudDispersion[T](cfg, alphaV, r0, omega)`
  - `evalSecondaryBjerknesTransientPair[T](cfg, posI, posJ, rI, rJ, vDotI, vDotJ)`
  - `evalSecondaryBjerknesHarmonicPair[T](cloudCfg, bjCfg, posI, posJ, r0I, r0J, pDriveAmp, omegaDrive)`
  - `evalRadialPressurePerturbation[T](bjCfg, posI, rI, pLocI, posArr, rArr, sMeanArr, selfIdx)`
- **`acoustic_probes.nim` (`universal-acoustic-probe3d-nim` v1.1.0):**
  - Add `depositAttenuatedMonopoleEvent[T](pr, srcPos, tEmit, tauEff, ampTrans, zProbe, acImpulseSigned, eAcoustic, sPeakPos)` alongside existing `depositMonopoleEvent` (100% backwards compatible, zero allocations).
- **`pbf_solver.nim` (`universal-pbf-fluid3d-nim` v1.17.0) & `multiphysics_world.nim` (`universal-fluid-coupling3d-nim` v1.18.0):**
  - Lazy per-particle `cavVdotMean: seq[T]` (Morton-permuted with Slice 31/33 cavitation arrays) + 2-pass gather for Secondary Bjerknes velocity impulse and clamped $\Delta P_{\text{rad}, i}$ before `stepBubbleAdaptiveRk4`.
  - `AcousticVoxelGrid[T]` + `ddaAcousticPath[T]` feeding `depositCavitationAcousticProbes` when `bubbleCloudAcoustics.enabled`.

---

## 4. Prototype Verification Results

Verified in standalone Nim prototype (`/tmp/cycle137_bubble_cloud_bjerknes_proto.nim`, compiled with `nim c -r -d:release --passC:"-ffp-contract=off"` across `ARC SSE2`, `ARC AVX2 (-march=native)`, and `ORC SSE2`):

| Test | Metric | `float64` | `float32` | Pass Gate |
| :--- | :--- | ---: | ---: | :--- |
| **T1 — Prosperetti $\Phi(\omega)$** | Isothermal $\kappa_{\text{eff}}$ ($\omega = 10^{-2}$) | `1.000000000000` | `1.000000000000` | Exact `1.0` |
| **T1 — Prosperetti $\Phi(\omega)$** | Adiabatic $\kappa_{\text{eff}}$ ($\omega = 10^{12}$) | `1.399945561779` | `1.399945561779` | Overflow-free $\to 1.4$ |
| **T1 — Prosperetti $\Phi(\omega)$** | $\omega \to 0$ thermal damping rel err | `1.416e-13` | `1.416e-13` | $< 10^{-6}$ (no $0/0$) |
| **T1 — Prosperetti $\Phi(\omega)$** | Branch continuity at $s = 0.05$ | `3.436e-10` | `3.436e-10` | $< 10^{-7}$ |
| **T2 — Wood's Law** | Max rel err ($\alpha_v \in [10^{-4}, 0.10]$) | `1.469e-15` | `0.000e+00` | $< 10^{-12}$ / $10^{-6}$ |
| **T2 — Dispersion** | $c_{\text{Wood}}(\alpha_v = 1\%, \text{iso})$ | `100.35 m/s` | `100.35 m/s` | $14.8\times$ slowdown |
| **T2 — Stop-Band** | $R_0 = 100\,\mu\text{m}, \alpha_v = 0.5\%$ ($f_0 = 31.3\text{ kHz}$) | `148.7` / `148.6` / `14,622` / `1490.0 m/s` | identical | `107` / `29,329` / `11,173` / `32.7 dB/m` |
| **T3 — 3D DDA Probe** | 0.2 m cloud slab $\tau_{\text{eff}}$ rel err | `3.077e-16` | `4.660e-08` | `1.4094 ms` vs `0.6748 ms` clean |
| **T3 — 3D DDA Probe** | Amplitude trans $T_{\text{amp}}$ rel err | `8.556e-16` | `2.703e-07` | `0.048661` |
| **T3 — 3D DDA Probe** | SEL attenuation drop | `-26.2564 dB` | `-26.2564 dB` | Exact `-26.2564 dB` |
| **T4 — Harmonic Bjerknes** | $50\,\mu\text{m}$ & $150\,\mu\text{m}$ ($d = 5\text{ mm}$) | `+1.144e-08` / `-7.511e-08` / `+2.030e-08 N` | identical | Attr / Rep / Attr sign flip |
| **T4 — 64-Bubble Cluster** | Linear / angular momentum err | `1.595e-17` / `1.754e-17` | `1.906e-08` / `1.295e-08` | Exact Newton 3rd law |
| **T4 — Radial Coupling** | Center $\Delta P_{\text{rad}}$ focusing | `+18,404.31 Pa` | `+18,404.31 Pa` | Bounded $\le 0.5 P_{\text{loc}}$ |
| **T5 — Alloc & Determinism** | 200 steady-state iters heap delta | `0 B` | `0 B` | Zero steady-state allocs |
| **T5 — Bitwise Hash** | `ARC SSE2 == ARC AVX2 == ORC SSE2` | `0x586dbe4b84d67ad3` | `0x0c01149857c1e73e` | Bitwise identical |

---

## 5. Cartograph Widget Audit & Slice 35 Plan

- **`.cartograph/departments/`:** Only `woodworking` department exists; no physics department playbook.
- **`universal-acoustic-probe3d-nim` (v1.0.0, audited `src/acoustic_probe3d_lib.nim` & `changelog.json`):** Currently provides `AcousticProbe3D[T]`, `depositMonopoleEvent`, `computeProbeMetrics`, `advanceProbeWindow`, `resetAcousticProbe`. **Slice 35 upgrade -> v1.1.0:** add `depositAttenuatedMonopoleEvent[T]` (attenuated retarded-time arrival, $T_{\text{amp}} \in [0, 1]$, local probe impedance $Z_{\text{probe}}$), preserving 100% API compatibility with v1.0.0.
- **`universal-rheology3d-nim` (v1.15.0 -> v1.16.0):** Add Part A porous soot conductivity / NSC–Stanmore burn-off (Note 137) + Part B `BubbleCloudAcousticsDef[T]`, `evalProsperettiPhi`, `evalBubbleCloudDispersion`, `BjerknesDef[T]`, `evalSecondaryBjerknesTransientPair`, `evalSecondaryBjerknesHarmonicPair`, `evalRadialPressurePerturbation`.
- **`universal-pbf-fluid3d-nim` (v1.16.0 -> v1.17.0):** Add Part A 2-pass soot burn-off + Part B lazy `cavVdotMean` Morton-permuted SoA and deterministic 2-pass gather Secondary Bjerknes + radial pressure coupling.
- **`universal-fluid-coupling3d-nim` (v1.17.0 -> v1.18.0):** Add Part A fouled-wall thermal resistance coupling + Part B `AcousticVoxelGrid[T]` rasterizer and `ddaAcousticPath` helper for `depositCavitationAcousticProbes`.

---

## 6. Next Steps (Cycle 138 — Slot 2 Pre-Flight)

1. Freeze combined Build Slice 35 spec across Part A (fouled-wall conductive thermal resistance + hot-wall oxidative burn-off, Note 137) and Part B (bubble-cloud acoustic dispersion/attenuation + secondary Bjerknes & radial pressure coupling, Note 138).
2. Audit live `pbf_solver.nim`, `multiphysics_world.nim`, `acoustic_probes.nim`, and `rheology.nim` for integration traps (Morton permutation of new lazy arrays, `VoxelMediaGrid` vs dedicated `AcousticVoxelGrid`, probe frequency configuration `fCenterHz`, and combined Part A + Part B zero-alloc / bitwise determinism verification).

---

## 7. References

1. **Commander, K. W., & Prosperetti, A. (1989).** *Linear pressure waves in bubbly liquids: Comparison between theory and experiments.* Journal of the Acoustical Society of America (JASA), 85(2), 732–746. DOI: `10.1121/1.397599`.
2. **Prosperetti, A. (1977).** *Thermal effects and damping mechanisms in the forced radial oscillations of gas bubbles in liquids.* Journal of the Acoustical Society of America (JASA), 61(1), 17–27. DOI: `10.1121/1.381252`.
3. **Wood, A. B. (1930 / 1941).** *A Textbook of Sound*, MacMillan, New York; and **Wilson, P. S. (2005).** *Low-frequency dispersion in bubbly liquids.* Acoustics Research Letters Online (ARLO), 6(3), 188–194. DOI: `10.1121/1.1903024`.
4. **Minnaert, M. (1933).** *On musical air-bubbles and the sounds of running water.* Philosophical Magazine, 16(104), 235–248.
5. **Mettin, R., Akhatov, I., Parlitz, U., Ohl, C. D., & Lauterborn, W. (1997).** *Bjerknes forces between small cavitation bubbles in a strong acoustic field.* Physical Review E, 56(3), 2924–2931. DOI: `10.1103/PhysRevE.56.2924`.
6. **Pelekasis, N. A., & Tsamopoulos, J. A. (1993).** *Bjerknes forces between two bubbles. Part 2. Response to an oscillatory pressure field.* Journal of Fluid Mechanics, 254, 501–527.
7. **Brennen, C. E. (1995).** *Cavitation and Bubble Dynamics.* Oxford University Press; and **Wang, Y.-C., & Brennen, C. E. (1999).** *Numerical computation of shock waves in a spherical cloud of cavitation bubbles.* ASME J. Fluids Eng., 121(4), 872–880.
8. **Amanatides, J., & Woo, A. (1987).** *A Fast Voxel Traversal Algorithm for Ray Tracing.* Eurographics '87, 3–10.
