# Note 134 — Per-Band Spectral Complex Refractive Index $(\eta_b, k_b)$, Selective-Absorber Coatings & Spectral Soot-Fouling Coupling (Cycle 133, Slot 1 — Build Slice 34 Research Part B)

**Date:** 2026-12-22  
**Cycle / Slot:** Cycle 133 / Slot 1 (Build Slice 34 Research Part B)  
**Prototype:** `vault/prototypes/cycle133_spectral_fresnel_selective_proto.nim`  
**Cartograph Audit:** Verified `.cartograph/departments` (`-> /home/box/.local/share/cartograph/Departments`, only `woodworking`) and `.cartograph/library` (`-> /home/box/.local/share/cartograph/Widget_Library`). Searched all `widget.json` files across `.cartograph/library` (`rg -l -i "fresnel|spectral|radiat|wsggm|optical|emissiv|soot|coat|refractive|microfacet|view.factor" .cartograph/library --glob "widget.json"`); matched only the four existing physics widgets:
- `universal-rheology3d-nim` (**v1.14.0**): WSGGM weights, soot/particle optics, combustion, radiation Positive-Majorant linearization.
- `universal-view-factor3d-nim` (**v1.4.0**): gray anisotropic Fresnel microfacet ray tracer, Weighted Sinkhorn–Knopp, SPD Hottel–Gebhart Cholesky.
- `universal-pbf-fluid3d-nim` (**v1.15.0**): PBF solver, species/soot transport.
- `universal-fluid-coupling3d-nim` (**v1.16.0**): monolithic thermal PCG, WSGGM edge assembly, wall coupling.

No standalone spectral Fresnel, selective-coating, or Planck-band widget exists. **Planned Slice 34 Cartograph Upgrade Plan (Part A + Part B unified; zero edits to `.cartograph/library/` or production deployments during research):**
- `universal-rheology3d-nim` **v1.14.0 -> v1.15.0**: add Part A 2-step combustion/thermophoresis + Part B `PlanckBandPartition`, `planckFraction`, `planckFractionDerivT`, `evalPlanckBandWeights`, `evalMultiBandEdgeFluxAndMajorant`, and `evalMultiBandDirichletFluxAndDiagTan`.
- `universal-view-factor3d-nim` **v1.4.0 -> v1.5.0**: add per-band `SpectralBandOptics[T]` (`eta_b, k_b, rho0_b, epsBase_b`), cancellation-free `evalFresnelExact`, Kirchhoff-preserving `evalSootFouledOptics`, shared-geometry multi-band micro-walk (`sampleSpectralMicroWalk`), per-band `cEffBand` post-pass normalization, and unified `rho_d = 0`-safe SPD Hottel–Gebhart Cholesky.
- `universal-pbf-fluid3d-nim` **v1.15.0 -> v1.16.0**: Part A lazy Morton-permuted species SoA & conservative flux-limited upwind SPH soot thermophoresis.
- `universal-fluid-coupling3d-nim` **v1.16.0 -> v1.17.0**: Part A cold-wall soot deposition (`wallFoulThickness`) wired into Part B per-band spectral soot-fouling dirty flagging + Dirichlet diagonal-tangent ambient radiation coupling.

---

## 1. Motivation & Physical Gaps After Slice 33

Build Slice 33 (`130-anisotropic-fresnel-microfacet-enclosures.md`, `132-slice33-build-results.md`) added gray anisotropic rough-specular microfacets and physical Fresnel $F(\theta_i; \eta, k)$, where every `RadiativePatch[T]` shares a single scalar `(fresnelEta, fresnelK)` across all $n_B \le 5$ WSGGM bands. Three coupled engineering regimes require per-band spectral optics:

1. **Spectrally Selective Absorbers & Radiative Coolers:** Solar-thermal selective coatings (high shortwave absorptivity $\alpha_{\text{SW}} \approx 0.94$ for $\lambda < 3\,\mu\text{m}$, low thermal-IR emissivity $\varepsilon_{\text{IR}} \approx 0.05$ for $\lambda > 3\,\mu\text{m}$) reach equilibrium temperatures hundreds of kelvins **above** a gray body under high-temperature/shortwave irradiation, while passive radiative coolers ($\alpha_{\text{SW}} \approx 0.08, \varepsilon_{\text{IR}} \approx 0.94$) equilibrate hundreds of kelvins **below** a gray body (Modest 2013 Ch. 3; Howell et al. 2020 Ch. 3).
2. **Dispersive Metals & Dielectrics Across Thermal Bands:** Real conductors (Au, Cu, Al, stainless steel) exhibit strong Drude/Hagen–Rubens dispersion ($\eta, k$ rising by $10\times$ from visible to far-IR), and dielectrics (silica/glass) transition from transparent/low-$k$ Fresnel reflectors in shortwave to strong Reststrahlen-band absorbers in mid/far-IR.
3. **Spectral Coupling with Slice 34 Part A Wall Soot Fouling:** Sub-micron flame soot deposited on cold walls (Note 133, $\delta_s = V_{\text{foul},w}/A_w$) has Rayleigh-regime wavelength-dependent absorption $\kappa_{\text{foul},b} \propto \lambda_b^{-\alpha}$ ($\alpha \approx 1$, Chang & Charalampopoulos 1990). A $2\,\mu\text{m}$ soot film darkens shortwave bands far faster than far-IR bands, and must modify **both** directional reflectance and emissivity consistently so Kirchhoff's law ($\varepsilon_b(\theta) + \rho_b(\theta) \equiv 1$) and isothermal equilibrium are never broken.

---

## 2. Exact Mathematical Formulation & Numerical Traps

### 2.1 Cancellation-Free, Overflow-Safe Complex Fresnel Reflectance & Emissivity
For an opaque medium with complex refractive index $\tilde{n}_b = \eta_b - i k_b$ ($\eta_b > 0, k_b \ge 0$) illuminated from $n_0 = 1$ at $\mu = \cos\theta_i \in [0, 1]$ ($s^2 = 1 - \mu^2$), define $p - i q = \sqrt{\tilde{n}_b^2 - s^2}$ with $p, q \ge 0$ (Born & Wolf 1999 §14.2; Modest 2013 §2.5):
$$u = \eta_b^2 - k_b^2 - s^2, \qquad v = 2\eta_b k_b, \qquad r = \operatorname{hypot}(u, v) = \sqrt{u^2 + v^2}$$

- **Trap 1 (Catastrophic Cancellation in $p$ for Far-IR Metals):** The textbook formula $p = \sqrt{\tfrac{1}{2}(r + u)}$ (used in Slice 33 `view_factors.nim:871`) suffers severe cancellation whenever $u < 0$ and $|u| \gg v$ (typical for IR metals where $k_b \gg \eta_b$, e.g. $\eta = 0.05, k = 80 \implies u \approx -6400, v = 8$). Computing $\varepsilon = 1 - R$ then loses a second round of digits when $R \to 1$. In `float32`, naive evaluation yields **`3.967%` relative error** on $\varepsilon$ (and loses 5.5 decimal digits even in `float64`).
- **Exact Cure (Kahan Sign-Branched Sqrt + Strictly Positive $\varepsilon_{s,p}$ Numerators):**
  $$u \ge 0 \implies p = \sqrt{\frac{r + u}{2}}; \qquad u < 0 \implies q = \sqrt{\frac{r - u}{2}},\; p = \frac{v}{2q}$$
  Using the exact algebraic identity $(\eta_b^2 - k_b^2)p + 2\eta_b k_b q \equiv p(r + s^2) \ge 0$ and $m^2 = \eta_b^2 + k_b^2$, directional absorptivity/emissivity is evaluated **without a single subtraction**:
  $$\varepsilon_s(\mu) = \frac{4 p \mu}{r + 2 p \mu + \mu^2}, \qquad \varepsilon_p(\mu) = \frac{4 p \mu (r + s^2)}{m^4 \mu^2 + r + 2 p \mu (r + s^2)}$$
  $$\varepsilon(\mu) = \frac{1}{2}\big(\varepsilon_s(\mu) + \varepsilon_p(\mu)\big), \qquad R(\mu) = 1 - \varepsilon(\mu)$$
  Dividing numerator and denominator of $\varepsilon_p$ by $\max(1, m^2)$ eliminates $m^4$ overflow in `float32` for arbitrarily large $k_b$. This reduces `float32` far-IR metal relative error from `3.967e-02` to **`1.060e-07`** ($374{,}000\times$ improvement) while matching exact dielectric limits (Brewster zero $R_p(\theta_B)=0$, TIR $R=1$, Walsh/Stern hemispherical emissivity to `3.331e-16` f64, and $k \to 0^+$ continuity to `2.220e-16`).

### 2.2 Exact Planck Blackbody Band Fractions $a_b(T)$ & Analytical Derivatives
To support explicit spectral cutoff bands $0 = \lambda_0 < \lambda_1 < \dots < \lambda_{n_B} = \infty$ ($n_B \le \text{MaxWsggBands} = 5$) alongside existing WSGGM polynomial gas/soot models, the Planck blackbody fraction $F_{0 \to \lambda T}$ ($\zeta = C_2 / (\lambda T)$, $C_2 = 14387.76877\,\mu\text{m}\cdot\text{K}$, Modest 2013 §1.7) is evaluated to `< 1e-15` using:
- The exponential series $\frac{15}{\pi^4}\sum_{m=1}^{16}\frac{e^{-m\zeta}}{m}(\zeta^3 + \frac{3\zeta^2}{m} + \frac{6\zeta}{m^2} + \frac{6}{m^3})$ for $\zeta \ge 2$;
- The complementary 16-point Gauss–Legendre integral $1 - \frac{15}{\pi^4}\int_0^\zeta \frac{x^3}{e^x - 1}\,dx$ for $\zeta < 2$.

Telescoping $a_b(T) = F_{0 \to \lambda_{b+1}T} - F_{0 \to \lambda_b T}$ guarantees $\sum_b a_b(T) \equiv 1$ identically, with exact analytical derivative:
$$\frac{d F_{0 \to \lambda T}}{dT} = \frac{15}{\pi^4}\frac{\zeta^4}{T(e^\zeta - 1)} \ge 0, \qquad \sum_{b=0}^{n_B-1} \frac{da_b}{dT} \equiv 0$$

### 2.3 Shared-Geometry Multi-Band Micro-Walk & Unified SPD Hottel–Gebhart Cholesky
Because microfacet geometry $(\alpha_x, \alpha_y, \text{NDF})$ is wavelength-independent in the geometric-optics regime, a **single** BVH raycast per macro-bounce and a **single** Heitz (2016) / Dupuy–Benyoub (2023) anisotropic VNDF micro-walk per hit updates an `array[MaxWsggBands, float64]` of per-band Fresnel survival weights $R_{\text{walk},b}$ simultaneously — **zero extra BVH raycasts and zero extra VNDF samples** relative to gray Slice 33.

- Each ray emits with per-band Kirchhoff weight $w_{0,b} = 1 - R_{\text{walk},b}^{(0)}$, accumulating per-band $c_{\text{eff},i,b} = \frac{1}{N_{\text{rays}}}\sum_r w_{0,b}^{(r)}$ and $\varepsilon_{i,b} = \varepsilon_{\text{base},i,b} \cdot c_{\text{eff},i,b}$.
- **Post-pass per band $b$:** Normalize `rawSsBands[b, i, j] /= (cEff[b, i] * cEff[b, j])`, run **Weighted Symmetric Sinkhorn–Knopp** per band $b$ (writing upper-triangle mirrored `symS[i,j] = symS[j,i]` for bit-exact `maxRec = 0.0`), and solve the **unified $\rho_d = 0$-safe SPD Hottel–Gebhart Cholesky** system:
  $$B_{ij}^{(b)} = A_i \delta_{ij} - \sqrt{\rho_{d,i,b}}\, S_{ij}^{(b)}\, \sqrt{\rho_{d,j,b}} \qquad (\rho_{d,i,b} = c_{\text{eff},i,b} - \varepsilon_{i,b} \ge 0)$$
  which requires **zero division by $\rho_{d,i,b}$** (handling pure opaque Fresnel conductors with $\rho_{d,i,b} = 0$ and diffuse-under-Fresnel coatings with $\rho_{d,i,b} > 0$ in one branchless SPD factorization).
- **Exact Isothermal Equilibrium:** Because $W_{ij}^{(b)} = W_{ji}^{(b)}$ per band, the multi-band net flux $Q_{ij}(T_i, T_j) = \sum_b W_{ij}^{(b)}\sigma(a_b(T_i)T_i^4 - a_b(T_j)T_j^4)$ vanishes **identically (`0.0 W`)** at uniform $T_i = T_j = T_0$ regardless of how $a_b(T)$ varies with $T$ or how dissimilar $(\eta_{i,b}, k_{i,b})$ are across patches.

### 2.4 Spectral Soot-Fouling Coupling (Slice 34 Part A $\leftrightarrow$ Part B)
For a cold-wall soot deposit of thickness $\delta_s = V_{\text{foul},w}/A_w \ge 0$ (Note 133) with Rayleigh spectral absorption $\kappa_{\text{foul},b} = \kappa_{\text{ref}}(\lambda_{\text{ref}}/\lambda_b)^{\alpha_{\text{soot}}}$ and porous-soot top-interface reflectance $R_{\text{soot},b}(\mu) = F(\mu; \eta_{\text{soot},b}, k_{\text{soot},b})$, the two-pass slant Beer–Lambert attenuation $\beta_b(\mu, \delta_s) = \exp(-2\kappa_{\text{foul},b}\delta_s / \max(\mu, 0.15)) \in (0, 1]$ gives:
$$R_{\text{eff},b}(\mu, \delta_s) = R_{\text{soot},b}(\mu) + \big(R_{\text{sub},b}(\mu) - R_{\text{soot},b}(\mu)\big)\,\beta_b(\mu, \delta_s), \qquad \varepsilon_{\text{eff},b}(\mu, \delta_s) = 1 - R_{\text{eff},b}(\mu, \delta_s)$$
This satisfies: (1) exact clean substrate at $\delta_s = 0$, (2) exact optically thick soot at $\delta_s \to \infty$, (3) monotone spectral darkening ($5.63\times$ faster in SW than FIR at $\delta_s = 2\,\mu\text{m}$), (4) exact directional Kirchhoff identity $\varepsilon_{\text{eff},b} + R_{\text{eff},b} \equiv 1$, and (5) exact reduction to Note 133's `evalFouledEmissivity` in the gray normal-incidence limit.

### 2.5 Trap 2 — Interior Symmetric Majorant vs. Dirichlet/Ambient Diagonal Tangent in Multi-Band PCG
For interior dynamic-dynamic radiative edges $(T_i, T_j)$, SPD symmetry requires the symmetric Positive-Majorant conductance $G_{ij}^{\text{maj}} = \max(Q_{ij}/(T_i - T_j), \sum_b W_{ij}^{(b)} \max(0, \dot{E}_b(T_i), \dot{E}_b(T_j), \dot{E}_b(T_m)))$. However, on **Dirichlet / fixed-ambient edges** $(T_i, T_{\text{amb}})$ with $T_{\text{amb}} \gg T_i$ (e.g., $T_{\text{sun}} = 5778\text{ K}$ irradiating an $867\text{ K}$ patch), evaluating $\max(\dot{E}_b(T_i), \dot{E}_b(T_{\text{amb}}))$ inflates the diagonal by $(T_{\text{amb}}/T_i)^3 \approx 300\times$ and stalls Picard convergence. Because a Dirichlet edge enters **only** the diagonal $A_{ii}$, using the strictly non-negative local diagonal tangent $G_{i,\text{amb}}^{\text{diag}} = \sum_b W_{i,\text{amb}}^{(b)}\max(0, \dot{E}_b(T_i))$ preserves SPD and restores **quadratic 6-iteration convergence** to `0.000e+00` error.

---

## 3. Prototype Verification Results (`cycle133_spectral_fresnel_selective_proto.nim`)

Compiled and verified with Nim 2.4.4 across `float64` & `float32`, `--mm:arc` (SSE2 & AVX2 `-march=native`), `--mm:orc` (SSE2), `-ffp-contract=off`, and `-d:nimAllocStats`:

| Gate | Invariant / Metric | `float64` Result | `float32` Result |
| :--- | :--- | :--- | :--- |
| **SF-1a** | Dielectric glass ($n=1.5$): $R(1)$ err / Brewster / TIR / Walsh $\varepsilon_h$ err / $k=0$ cont | `3.469e-17` / `0.0` / `0.0` / `3.331e-16` / `2.220e-16` | `2.146e-08` / `0.0` / `0.0` / `2.085e-08` / `5.960e-08` |
| **SF-1b** | Far-IR Metal ($n=0.05, k=80, \mu=0.7$, $\varepsilon=3.325\times 10^{-5}$): exact vs naive relErr | `0.000e+00` vs `2.817e-11` | `1.060e-07` vs **`3.967e-02`** ($374{,}000\times$ cure) |
| **SF-2** | 4-band Planck weights: $\max|\sum a_b - 1|$ / $\max|\sum a_b'|$ / FD deriv err | `0.000e+00` / `2.711e-20` / `1.691e-11` | `0.000e+00` / `2.711e-20` / `1.691e-11` |
| **SF-3** | 6-patch dissimilar spectral+fouled anisotropic cavity: `maxTele` / `maxWCE` / `maxRec` / `maxClose` / `maxIsoQ` | `6.661e-16` / `5.551e-15` / `0.0` / `5.436e-15` / **`0.0 W`** | `6.661e-16` / `5.329e-15` / `0.0` / `5.492e-15` / **`0.0 W`** |
| **SF-4** | Solar irradiation ($5778\text{ K}, F=5\times 10^{-4}$): Gray / Selective / Cooler $T_{\text{eq}}$ | `867.13 K` (`err=0.0`, 6 iters) / **`1099.36 K`** (`+232.22 K`) / **`515.47 K`** (`-351.66 K`) | Same (`583.88 K` spectral spread) |
| **SF-5** | Spectral soot fouling on Gold ($\mu=0.8$, $0 \to 2 \to 100\,\mu\text{m}$): SW vs FIR darkening, Kirchhoff err | `86.47%` SW vs `15.36%` FIR ($5.63\times$), `max|eps+R-1|=0.0` | `86.47%` SW vs `15.36%` FIR, `max|eps+R-1|=2.980e-08` |
| **SF-6** | 40-step stiff multi-band nonlinear PCG ($300\text{–}2400\text{ K}$): max Picard iters / First-Law err | `14` iters / `2.153e-16` | `14` iters / `4.305e-16` |
| **ALLOC** | 40-step steady-state heap allocations (ARC & ORC) | `(allocCount: 0, deallocCount: 0)` | `(allocCount: 0, deallocCount: 0)` |
| **DET** | Cross-ISA & Cross-GC hash (`ARC SSE2 == ARC AVX2 == ORC SSE2`) | `0xae21159f77ef2758` | `0x4bcab86160f8826b` |

---

## 4. References

1. Modest, M. F. (2013). *Radiative Heat Transfer* (3rd ed.). Academic Press. (§1.7 Planck blackbody fraction; §2.5 complex Fresnel relations; Ch. 3 selective coatings & Walsh/Stern hemispherical emissivity; §12.3 soot optics).
2. Howell, J. R., Mengüç, M. P., Daun, K., & Siegel, R. (2020). *Thermal Radiation Heat Transfer* (7th ed.). CRC Press. (Ch. 2–3 Fresnel relations, Kirchhoff's law, selective surfaces; Ch. 5–6 spectral enclosure exchange).
3. Born, M., & Wolf, E. (1999). *Principles of Optics* (7th ed.). Cambridge University Press. (§14.2 optics of metals & complex Snell's law).
4. Heitz, E., Hanika, J., d'Eon, E., & Dachsbacher, C. (2016). *Multiple-Scattering Microfacet BSDFs with the Smith Model*. ACM Transactions on Graphics (SIGGRAPH), 35(4), 58:1–58:14.
5. Dupuy, J., & Benyoub, A. (2023). *Sampling Visible GGX Normals with Spherical Caps*. Computer Graphics Forum (EGSR), 42(8), e14887.
6. Smith, T. F., Shen, Z. F., & Friedman, J. N. (1982). *Evaluation of Coefficients for the Weighted Sum of Gray Gases Model*. ASME Journal of Heat Transfer, 104(4), 602–608.
7. Chang, H., & Charalampopoulos, T. T. (1990). *Determination of the Wavelength Dependence of Refractive Indices of Flame Soot*. Proceedings of the Royal Society of London A, 430(1880), 577–591.
