# Note 125 — Soot & Particle-Cloud Spectral Coupling (WSGGM + Soot $f_v$, Rayleigh–Mie–Geometric Extinction & Luminous Flame Heat Release)

**Cycle:** 124 (Slot 0 — Research, Synthesis & Vault Building for Build Slice 32)
**Date:** 2026-12-21
**Scope:** Extend Slice 30's non-gray Smith (1982) WSGGM participating-media radiation (`WsggModel[T]`, `VoxelMediaGrid[T]`, `ddaAccumulateRayMultiBandScatter`, `buildHottelGebhartZeroAlloc`, `evalWsggEdgeLinearization`) with (1) luminous soot spectral absorption ($\kappa_\lambda = C_0 f_v / \lambda$, Felske–Tien gray superposition & 2-band Gauss–Planck non-gray soot), (2) unified Rayleigh–Mie–Geometric particle-cloud absorption and anisotropic transport scattering ($Q_{\text{abs}}, Q_{\text{sca}}, g$), and (3) SPD-preserving soot scalar transport & exothermic combustion heat-release coupling into `PhysicsWorld[T]`'s monolithic thermal PCG — all generic over `T: SomeFloat`, zero-allocation in steady state, and bitwise deterministic.

---

## 1. Cartograph Audit (Departments & Widget Library)

- **Departments (`.cartograph/departments/`):** Only `woodworking` exists; no physics/radiation/combustion department.
- **Widget Library (`.cartograph/library/`):** Searched all `widget.json` manifests for `soot|wsgg|spectral|mie|rayleigh|microfacet|ggx|beckmann|radiat|participating|view.factor`.
  - **Zero** existing soot, Mie/Rayleigh particle-cloud, or combustion-radiation widgets exist.
  - **Three existing validated Nim widgets** are the exact extension targets for Build Slice 32 (zero duplicate widgets needed):
    1. `universal-rheology3d-nim` (`v1.12.0` $\to$ `v1.13.0`): Soot spectral models (exact pentagamma Felske–Tien reference, Planck/Rosseland/Felske–Tien gray means, 2-band Gauss–Planck soot WSGGM preset), Rayleigh–Mie–Geometric particle-cloud optical efficiencies, and Arrhenius soot formation/oxidation + combustion heat release.
    2. `universal-view-factor3d-nim` (`v1.2.0` $\to$ `v1.3.0`): Lazy continuum absorption channel `kappaCont: seq[T]` on `VoxelMediaGrid[T]` and band-0-inclusive continuum absorption `ka = kBands[b] * pWc + kCont` inside `ddaAccumulateRayMultiBandScatter`.
    3. `universal-fluid-coupling3d-nim` (`v1.14.0` $\to$ `v1.15.0`): Zero-alloc PBF-to-voxel soot/particle-cloud optical rasterizer with dirty gating (`kappaDirtyEps`) and conservative exothermic combustion heat-release RHS assembly into the monolithic SPD thermal PCG.

---

## 2. Luminous Soot Spectral Radiation & WSGGM Superposition

### 2.1 Rayleigh-Limit Soot Absorption & Exact Analytical Means
For primary flame soot spherules ($d_p \approx 10\text{--}50\text{ nm}$, thermal infrared $\lambda \sim 1.5\text{--}5\,\mu\text{m}$, size parameter $x = \pi d_p / \lambda \ll 1$), Rayleigh absorption dominates scattering ($Q_{\text{sca}} / Q_{\text{abs}} \propto x^3 \ll 1$) and the spectral absorption/extinction coefficient follows Modest (*Radiative Heat Transfer*, 4th ed., Eq. 11.126):

$$\kappa_\lambda = \beta_\lambda = \frac{C_0 f_v}{\lambda}, \qquad C_0 = 6\pi E(m_{\text{avg}}) = \frac{36\pi n k}{(n^2 - k^2 + 2)^2 + 4 n^2 k^2}$$

where $m = n - i k$ is the spectrally averaged complex refractive index of soot and $f_v \in [0, 1)$ is the soot volume fraction (typical luminous hydrocarbon flames: $f_v \sim 10^{-7}\text{--}10^{-5}$). Representative literature presets (verified in Nim):

| Soot Preset | Reference | $n$ | $k$ | $E(m)$ | $C_0 = 6\pi E(m)$ | $\kappa_m(1\text{ ppm}, 1500\text{ K})$ |
| :--- | :--- | :---: | :---: | :---: | :---: | :---: |
| Propane / Methane | Dalzell & Sarofim (1969), *JHT* 91(1) | 1.57 | 0.56 | 0.2595 | 4.8922 | $1.8973\text{ m}^{-1}$ |
| Hydrocarbon IR avg | Chang & Charalampopoulos (1990), *Proc. R. Soc. A* 430 | 1.75 | 0.58 | 0.2302 | 4.3389 | $1.6828\text{ m}^{-1}$ |
| Luminous flame | Lee & Tien (1981), *18th Symp. Combust.* | 1.90 | 0.55 | 0.1927 | 3.6323 | $1.4087\text{ m}^{-1}$ |
| Methane WSGG | Cassol et al. (2014), *IJHMT* 79 | — | — | 0.2175 | 4.1000 | $1.5900\text{ m}^{-1}$ |

Integrating $\kappa_\lambda = C_0 f_v / \lambda$ against the Planck blackbody distribution $E_{b\lambda}(T)$ and $\partial E_{b\lambda}/\partial T$ with $C_2 = h c_0 / k_B = 1.438776877 \times 10^{-2}\text{ m}\cdot\text{K}$ gives the exact analytical Planck-mean and Rosseland-mean absorption coefficients (Modest Eq. 11.127–11.128):

$$\kappa_P = \frac{360\,\zeta(5)}{\pi^4}\,\frac{C_0 f_v T}{C_2} = 3.832229\,\frac{C_0 f_v T}{C_2}, \qquad \kappa_R = \frac{4\pi^4}{90\,\zeta(3)}\,\frac{C_0 f_v T}{C_2} = 3.601571\,\frac{C_0 f_v T}{C_2}$$

Because $\kappa_P$ and $\kappa_R$ differ by only $6.4\%$, Felske & Tien (1973, *Combust. Sci. Technol.* 7(1):25–31) recommend the single-band gray mean:

$$\kappa_m = 3.72\,\frac{C_0 f_v T}{C_2}$$

### 2.2 Exact Non-Gray Soot Emissivity & 2-Band Gauss–Planck Quadrature
For an isothermal soot layer of optical parameter $\xi = C_0 f_v T L / C_2$, the exact non-gray total emissivity is (Felske & Tien 1973; Modest Ch. 11):

$$\varepsilon_s(\xi) = 1 - \frac{15}{\pi^4}\int_0^\infty \frac{u^3 e^{-\xi u}}{e^u - 1}\,du = 1 - \frac{15}{\pi^4}\,\psi^{(3)}(1 + \xi), \qquad \psi^{(3)}(z) = 6\sum_{n=0}^\infty (z + n)^{-4}$$

Evaluating $\psi^{(3)}(1 + \xi)$ to $< 10^{-14}$ via shift + Euler–Maclaurin in Nim yields the exact benchmark error of gray vs. 2-band non-gray soot across $\xi \in [10^{-3}, 20]$:

- **2-Point Gauss–Planck Quadrature (Exact Moments $m_0..m_3$):** Matching the first four spectral moments of $d\mu(u) = \frac{15}{\pi^4}\frac{u^3}{e^u - 1}\,du$ ($m_0 = 1$, $m_1 = 3.832229$, $m_2 = 40\pi^2/21 = 18.79925$, $m_3 = 10800\,\zeta(7)/\pi^4 = 111.7983$) gives exact positive quadrature nodes and weights:
  $$w_1 = 0.721177,\quad k_1 = 2.571168; \qquad w_2 = 0.278823,\quad k_2 = 7.093977$$

| Model | Max Abs Error vs. Exact $\varepsilon_s(\xi)$ | Max Rel Error ($\xi \in [10^{-3}, 20]$) | Bands Used |
| :--- | :---: | :---: | :---: |
| Gray Planck mean ($3.8322$) | `0.06981` | `8.92%` | 0 extra (superposed) |
| Gray Felske–Tien ($3.72$) | `0.06131` | `7.83%` | 0 extra (superposed) |
| Gray Rosseland mean ($3.6016$) | `0.05182` | `6.62%` | 0 extra (superposed) |
| **2-Band Gauss–Planck Soot** | **`0.02070`** | **`2.24%`** | **2 bands ($\le$ `MaxWsggBands = 5`)** |

### 2.3 Exact Gas + Soot Superposition Theorem Inside `MaxWsggBands = 5`
A critical bottleneck in naive Cassol et al. (2014) tensor-product WSGGM ($J_{\text{gas}} \times J_{\text{soot}}$) is band-count explosion ($4 \times 3 = 12$ bands, tripling Hottel–Gebhart Cholesky & DDA costs). We avoid this cleanly with two complementary modes that **both** fit inside our existing `MaxWsggBands = 5`:

1. **Mode A — Gray Continuum Superposition on Smith (1982) Gas WSGGM (Zero Band Explosion):**
   Add the continuum absorption $\kappa_{\text{cont}}(\mathbf{x}) = \kappa_s(\mathbf{x}) + \kappa_{a,p}(\mathbf{x})$ to **every** band $b \in \{0, 1, \dots, J\}$ — **crucially including band 0** (the clear-gas window, where $K_0 = 0$):
   $$\kappa_{a,b}(\mathbf{x}) = K_b\,P_{wc}(\mathbf{x}) + \kappa_{\text{cont}}(\mathbf{x}), \qquad \kappa_{e,b}(\mathbf{x}) = \kappa_{a,b}(\mathbf{x}) + \sigma_{\text{tr}}(\mathbf{x})$$
   **Exact Superposition Identity:** Because $\sum_{b=0}^J a_b(T) = 1$, an isothermal path of length $L$ satisfies:
   $$\varepsilon_{\text{mix}}(T, L) = \sum_{b=0}^J a_b(T)\left(1 - e^{-(K_b P_{wc} + \kappa_{\text{cont}})L}\right) = 1 - e^{-\kappa_{\text{cont}} L}(1 - \varepsilon_{\text{gas}}) = \varepsilon_{\text{gas}} + \varepsilon_{\text{cont}} - \varepsilon_{\text{gas}}\varepsilon_{\text{cont}}$$
   This **automatically** enforces the Hottel–Sarofim gas–soot spectral overlap correction $-\varepsilon_{\text{gas}}\varepsilon_{\text{cont}}$, preserves Kirchhoff's law & exact isothermal detailed balance ($T_i = T_j = T_g \implies Q_{\text{net}} = 0$), and preserves SPD Positive-Majorant linearization in `evalWsggEdgeLinearization`.
2. **Mode B — Pure Non-Gray 2-Band Gauss–Planck Soot (`wpkSootGaussPlanck2`):**
   For soot-dominated luminous smoke/flames without gas bands, initialize `WsggModel[T]` with `nAbsBands = 2`, $a_0 = 0$, $a_1 = 0.721177$, $a_2 = 0.278823$, $K_1 = 2.571168\,C_0 T_{\text{ref}} / C_2$, $K_2 = 7.093977\,C_0 T_{\text{ref}} / C_2$ (voxel field stores $f_v$). Cuts non-gray soot error to `2.24%` while reusing the exact same 5-band DDA + Hottel–Gebhart solver.

---

## 3. Unified Particle-Cloud Spectral Coupling (Rayleigh $\to$ Mie $\to$ Geometric Optics)

For a cloud of spherical particles (soot agglomerates, pulverized coal/char, fly ash, mist droplets, regolith dust) with volume fraction $f_{v,p}$, Sauter mean diameter $d_p$, and complex refractive index $m = n - i k$ ($n \ge 1, k \ge 0$), the projected geometric cross-section per unit volume is $A_p = \frac{3 f_{v,p}}{2 d_p}$ and:

$$\kappa_{a,p} = \frac{3 f_{v,p}}{2 d_p}\,Q_{\text{abs}}(x_m, m), \qquad \sigma_{s,p} = \frac{3 f_{v,p}}{2 d_p}\,Q_{\text{sca}}(x_m, m), \qquad \sigma_{\text{tr},p} = (1 - g(x_m))\,\sigma_{s,p}$$

where the Planck-weighted mean size parameter is $x_m = \frac{\pi d_p}{\lambda_m(T)} = \frac{3.832229\,\pi d_p T}{C_2}$.

### 3.1 Smooth, $C^\infty$, Physically Bounded Crossover
Using exact Rayleigh dipole factors $E(m) = -\operatorname{Im}\!\left(\frac{m^2-1}{m^2+2}\right)$, $F(m) = \left|\frac{m^2-1}{m^2+2}\right|^2$, and normal-incidence Fresnel geometric absorptance $\varepsilon_{\text{geo}} = 1 - \frac{(n-1)^2 + k^2}{(n+1)^2 + k^2} \in [0, 1]$:

$$Q_{\text{abs}}^{\text{Ray}} = 4 x_m E(m), \qquad Q_{\text{sca}}^{\text{Ray}} = \frac{8}{3} x_m^4 F(m)$$

$$Q_{\text{abs}} = \varepsilon_{\text{geo}}\left(1 - \exp\!\left(-\frac{Q_{\text{abs}}^{\text{Ray}}}{\varepsilon_{\text{geo}}}\right)\right), \qquad Q_{\text{sca}} = \frac{(2 - \varepsilon_{\text{geo}})\,Q_{\text{sca}}^{\text{Ray}}}{(2 - \varepsilon_{\text{geo}}) + Q_{\text{sca}}^{\text{Ray}}}, \qquad g = g_\infty\,\frac{x_m^2}{x_m^2 + 4}$$

**Verified Analytical Limits (Measured in Nim at $T = 1500\text{ K}, f_v = 10^{-5}, m = 1.75 - 0.58i$):**
- **Rayleigh limit ($d_p = 10\text{ nm}, x_m = 0.0126$):** $Q_{\text{abs}} = 0.0115$, $Q_{\text{sca}} = 0$, $g = 0$, $\kappa_{a,p} = 17.2226\text{ m}^{-1}$ vs. Modest Planck-mean soot $17.3352\text{ m}^{-1}$ (`rel diff = 6.49e-3`, exact $O(x_m) \to 0$ convergence, $d_p$ cancels identically).
- **Mie peak ($d_p = 2\,\mu\text{m}, x_m = 2.51$):** $Q_{\text{abs}} = 0.8209$, $Q_{\text{sca}} = 1.0718$, $Q_{\text{ext}} = 1.8927$, $g = 0.5200$, $\sigma_{\text{tr},p} = 3.8588\text{ m}^{-1}$.
- **Geometric-optics limit ($d_p = 200\,\mu\text{m}, x_m = 251.0$):** $Q_{\text{ext}} = 2.000000$ (exact Extinction Paradox), $Q_{\text{abs}} = 0.886199 = \varepsilon_{\text{geo}}$, $Q_{\text{sca}} = 1.113801 = 2 - \varepsilon_{\text{geo}}$, $\kappa_{a,p} = \frac{3 \varepsilon_{\text{geo}} f_v}{2 d_p}$.
- **Strict bounds:** $Q_{\text{abs}} \ge 0$, $Q_{\text{sca}} \ge 0$, $\omega = Q_{\text{sca}} / Q_{\text{ext}} \in [0, 1]$, $g \in [0, 1)$, zero divisions by zero, branch-free & zero-allocation.

---

## 4. VoxelMediaGrid, P1 Diffusion & Coupled Combustion Heat Release

### 4.1 `VoxelMediaGrid[T]` Extension (Zero Overhead When Inactive)
Add a single lazy array `kappaCont*: seq[T]` (allocated only when soot or particle-cloud continuum absorption is active) alongside existing `kappa` ($P_{wc}$) and `sigmaScat` ($\sigma_{\text{tr}}$). Inside `ddaAccumulateRayMultiBandScatter`:
```nim
let kCont = if hasCont: max(0.0, float64(g.kappaCont[cIdx])) else: 0.0
...
let ka = kBands[b] * pWc + kCont
let ke = ka + sigTr
```
- When `kappaCont.len == 0`, `hasCont == false` and existing Slice 30 bit-exact hashes are 100% preserved.
- In P1 / Rosseland flux-limited fluid-fluid diffusion (`evalFluidRadP1Conductance`), the effective extinction becomes $\beta_{\text{eff},b} = K_b P_{wc} + \kappa_{\text{cont}} + \sigma_{\text{tr}}$, automatically limiting optically thick soot clouds to the Rosseland diffusion limit $k_{R} = \frac{16\sigma T^3}{3\beta_{\text{eff}}}$.

### 4.2 Soot Scalar Transport & Exothermic Combustion Heat Release (SPD-Safe)
- **Lazy per-particle soot volume fraction `sootFv: seq[T]`** (and optional particle-cloud `partFv: seq[T]`), Morton-permuted in lockstep with `PbfFluidSystem` only when enabled (`len == 0` when disabled $\implies$ zero overhead).
- **Diffusion:** Reuses Slice 31's conservative M-matrix SPD Wendland C2 species diffusion PCG (`evalPbfSpeciesPairConductance`) with Schmidt number $\text{Sc}_{\text{soot}}$, preserving exact soot mass conservation and strict bounds $f_v \in [0, f_{v,\max}]$.
- **Kinetics (Simplified Leung–Lindstedt–Jones / Arrhenius Nucleation–Growth–Oxidation):**
  $$\frac{df_v}{dt} = \underbrace{A_f\,Y_{\text{fuel}}\,\exp(-T_{a,f}/T)\,(f_{v,\max} - f_v)}_{\text{formation } \ge 0} - \underbrace{A_{\text{ox}}\,Y_{\text{O2}}\,\exp(-T_{a,\text{ox}}/T)\,f_v}_{\text{oxidation } \ge 0}$$
  Integrated with exact analytical exponential Euler (unconditionally positive & bounded in $[0, f_{v,\max}]$ for any $\Delta t > 0$!).
- **Exothermic Heat Release:** $\Delta Q_{\text{comb},i} = m_i\,\Delta H_c\,\Delta Y_{\text{burned},i} \ge 0$ enters strictly as a **known explicit RHS source** in `applyCoupledThermalImplicitPcg` (just like `heatSourceW`), leaving the monolithic thermal matrix $A$ **100% symmetric positive definite (SPD)** and preserving exact First-Law energy balance:
  $$\Delta E_{\text{thermal}} + Q_{\text{rad,amb}} = Q_{\text{comb}} + Q_{\text{wall}}$$

---

## 5. Planned Verification Gates (For Slice 32 Pre-Flight in Cycle 126)

1. **`SOOT-1` (Exact Felske–Tien & 2-Band Gauss–Planck):** Verify `evalSootTotalEmissivityExact` pentagamma round-trip, $\partial\varepsilon_s/\partial\xi|_{\xi=0} = 3.832229$, gray Felske–Tien error $\le 0.062$, and 2-band Gauss–Planck error $\le 0.021$ across $\xi \in [10^{-3}, 20]$.
2. **`SOOT-2` (Gas + Soot Exact Superposition & Band-0 Extinction):** Verify `ddaAccumulateRayMultiBandScatter` with `kappaCont > 0` matches $\varepsilon_{\text{gas}} + \varepsilon_{\text{cont}} - \varepsilon_{\text{gas}}\varepsilon_{\text{cont}}$ to $< 10^{-12}$ and breaks band-0 transparency while preserving exact isothermal detailed balance ($|Q_{\text{net}}| < 10^{-12}$).
3. **`PART-1` (Rayleigh–Mie–Geometric Crossover):** Verify $d_p \to 0$ matches Modest Planck soot ($< 1\%$), $d_p \to \infty$ matches $Q_{\text{ext}} = 2.0$, $Q_{\text{abs}} = \varepsilon_{\text{geo}}$, $Q_{\text{sca}} = 2 - \varepsilon_{\text{geo}}$, and $\sigma_{\text{tr}} = (1-g)\sigma_s \ge 0$.
4. **`COMB-1` (Soot Transport + Luminous Flame First-Law Energy Balance):** Verify exponential-Euler soot kinetics bounds $f_v \in [0, f_{v,\max}]$, M-matrix soot diffusion mass conservation, and First-Law energy balance with exothermic combustion heat release + luminous radiative cooling to walls.
5. **`REG-1 / ALLOC-1 / DET-1`:** Disabled lazy arrays `sum(lens) == 0`, `(0, 0)` steady-state allocs, and bitwise-exact `S == T1 == T4 == T8 == ARC SSE2 == ARC AVX2 == ORC SSE2` hashes.

---

## 6. References

1. M. F. Modest & S. Mazumder, *Radiative Heat Transfer*, 4th ed., Academic Press (2021), Ch. 11 (Eqs. 11.126–11.128) & Ch. 20.
2. J. D. Felske & C. L. Tien, "Calculation of the emissivity of luminous flames," *Combustion Science and Technology* 7(1):25–31 (1973).
3. F. Cassol, R. Brittes, F. H. R. França & O. A. Ezekoye, "Application of the weighted-sum-of-gray-gases model for media composed of arbitrary concentrations of H₂O, CO₂ and soot," *Int. J. Heat Mass Transfer* 79:796–806 (2014).
4. W. H. Dalzell & A. F. Sarofim, "Optical constants of soot and their application to heat-flux calculations," *ASME J. Heat Transfer* 91(1):100–104 (1969).
5. H. Chang & T. T. Charalampopoulos, "Determination of the wavelength dependence of refractive indices of flame soot," *Proc. R. Soc. Lond. A* 430(1880):577–591 (1990).
6. S. C. Lee & C. L. Tien, "Optical constants of soot in hydrocarbon flames," *18th Symp. (Int.) on Combustion*, 1159–1166 (1981).
7. H. C. van de Hulst, *Light Scattering by Small Particles*, Dover (1957), Ch. 11 (Anomalous Diffraction Theory); C. F. Bohren & D. R. Huffman, *Absorption and Scattering of Light by Small Particles*, Wiley (1983).
8. K. M. Leung, R. P. Lindstedt & W. P. Jones, "A simplified reaction mechanism for soot formation in nonpremixed flames," *Combustion and Flame* 87(3–4):289–305 (1991).
