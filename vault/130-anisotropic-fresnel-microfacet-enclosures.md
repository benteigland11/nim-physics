# Note 130 — Anisotropic Rough-Specular Microfacets ($\alpha_x \ne \alpha_y$) & Angle-Dependent Grazing Fresnel $F(\theta_i)$ Radiative Enclosures

**Cycle:** 129 (Slot 1 — Build Slice 33 Research Part B)
**Date:** 2026-12-21
**Target Modules:** `src/nim_physics/fluid/view_factors.nim`, `cg/universal_view_factor3d_nim/src/view_factor3d_lib.nim` (v1.3.0 -> v1.4.0)
**Live Verification Prototype:** `vault/prototypes/cycle129_aniso_fresnel_microfacets.nim`

---

## 1. Motivation & Cartograph Audit

Build Slice 32 (`126-rough-specular-microfacet-radiative-enclosures.md`, `128-slice32-build-results.md`) upgraded `view_factors.nim` and `universal-view-factor3d-nim` (v1.3.0) with isotropic GGX & Beckmann rough-specular microfacets via Heitz et al. (2016) exact Smith multiple-scattering micro-walks, assuming:
1. **Isotropic roughness** ($\alpha_x = \alpha_y = \alpha$) using an arbitrary Duff et al. (2017) ONB around the hit normal, and
2. **Angle-independent specular reflectivity** ($\rho_s = \text{const}$ over the hemisphere).

Real engineering radiative enclosures (brushed stainless-steel heat shields, milled aluminum optical baffles, extruded heat-sink channels, dielectric glass viewports, ceramic furnace linings) violate both assumptions:
- **Directional surface lay ($\alpha_x \ne \alpha_y$):** Machined or brushed surfaces scatter thermal radiation tightly along the groove axis ($\alpha_x \ll 1$) and broadly across the grooves ($\alpha_y \sim 0.5\text{--}0.9$), strongly altering axial vs. transverse radiative transport down corridors and ducts.
- **Grazing Fresnel reflectivity ($F(\theta_i) \to 1$ as $\theta_i \to 90^\circ$):** Smooth glass ($n = 1.5$) has normal reflectance $F(1) = 0.04$ but hemispherical reflectance $\bar{\rho}_{hh} = 0.09178$ ($2.29\times$ higher) due to grazing reflection; conductors (steel, aluminum) exhibit a metallic Brewster reflectance minimum around $75^\circ\text{--}86^\circ$ (peaking directional emissivity) before reflecting $100\%$ at grazing incidence, and roughening a metallic or dielectric surface raises hemispherical emissivity dramatically via micro-cavity multiple-bounce trapping.

### Cartograph Registry & Department Audit
- **Departments (`.cartograph/departments/`):** Inspected on disk; only `woodworking` exists (no physics/optics department).
- **Widget Library (`.cartograph/library/universal/`):** Audited all 32 installed Nim widgets (`universal-view-factor3d-nim` v1.3.0, `universal-rheology3d-nim` v1.13.0, `universal-onb3d-nim`, `universal-fluid-coupling3d-nim` v1.15.0, `universal-pbf-fluid3d-nim` v1.14.0, etc.). No standalone Fresnel or anisotropic microfacet widget exists.
- **Cartograph Plan for Slice 33 Part B:**
  - **Upgrade `universal-view-factor3d-nim` v1.3.0 -> v1.4.0** in place with anisotropic GGX/Beckmann VNDF + exact dielectric/conductor/Schlick Fresnel + Kirchhoff-consistent micro-walk emission/reflection + patch-anchored tangent frames (reusing `universal-onb3d-nim` as the degenerate-tangent fallback at sphere poles/collapsed edges).
  - **Reuse `universal-rheology3d-nim`'s existing `projectSpecularWeightedSinkhornZeroAlloc` and `buildSpecularHottelExchangeZeroAlloc` UNCHANGED** (Section 3.3 proves exact mathematical invariance under the Kirchhoff-normalized representation!).

---

## 2. Anisotropic Rough-Specular Microfacets ($\alpha_x \ne \alpha_y$)

### 2.1 Pole-Safe Anisotropic Smith $\Lambda$ & VNDF Sampling

In the patch's local tangent frame $(\hat{\mathbf{t}}, \hat{\mathbf{b}}, \hat{\mathbf{n}})$ with roughness $(\alpha_x, \alpha_y)$ along $(\hat{\mathbf{t}}, \hat{\mathbf{b}})$:

- **Anisotropic GGX Smith $\Lambda$** (Heitz 2014, overflow-free and singularity-free at $\omega_x = \omega_y = 0$):
  $$\Lambda_{\text{GGX}}(\boldsymbol{\omega}; \alpha_x, \alpha_y) = \frac{1}{2}\left(\sqrt{1 + \frac{(\alpha_x \omega_x)^2 + (\alpha_y \omega_y)^2}{\omega_z^2}} - 1\right).$$
- **Anisotropic Beckmann Smith $\Lambda$** (Heitz 2014, non-negative, pole-safe):
  $$a(\boldsymbol{\omega}) = \frac{|\omega_z|}{\sqrt{(\alpha_x \omega_x)^2 + (\alpha_y \omega_y)^2}}, \qquad \Lambda_{\text{Beckmann}}(\boldsymbol{\omega}) = \max\!\left(0,\, \frac{1}{2}\left[\frac{e^{-a^2}}{a\sqrt{\pi}} - \operatorname{erfc}(a)\right]\right).$$
- **Anisotropic GGX VNDF (Dupuy & Benyoub 2023):** Stretch $\mathbf{v}_h = \operatorname{normalize}(\alpha_x \omega_x, \alpha_y \omega_y, \omega_z)$ with true signed $\omega_z \in (-1, 1]$, sample the spherical cap $\mathbf{h} = \mathbf{c} + \mathbf{v}_h$, and unstretch $\mathbf{m} = \operatorname{normalize}(\alpha_x h_x, \alpha_y h_y, \max(0, h_z))$.
- **Anisotropic Beckmann VNDF (Heitz 2014/2016):** Stretch $\mathbf{v}_h = \operatorname{normalize}(\alpha_x \omega_x, \alpha_y \omega_y, \omega_z)$, sample isotropic stretched slopes $(s_x, s_y)$ via the Slice 32 horizon-singularity-free 1D bisection+Newton + Winitzki/Halley `erfinvApprox`, rotate by $\phi_v = \operatorname{atan2}(v_{h,y}, v_{h,x})$ to $(r_x, r_y)$, and unstretch $\mathbf{m} = \operatorname{normalize}(-\alpha_x r_x, -\alpha_y r_y, 1)$.
- **Exact Mirror Threshold:** Trigger the exact mirror fast path **only** when $\max(\alpha_x, \alpha_y) \le 10^{-4}$ (never when only one axis is smooth, e.g. 1D cylindrical brushing $\alpha_x = 10^{-4}, \alpha_y = 0.6$).

### 2.2 Trap 1 — Arbitrary Duff ONB Breaks Rigid-Body Rotation Covariance

When $\alpha_x = \alpha_y$, the microfacet NDF is azimuthally symmetric so `vfBuildOnb(nrm)` (Duff et al. 2017) is exact. When $\alpha_x \ne \alpha_y$, `vfBuildOnb(nrm)` depends on world-space axes (with a sign jump at $n_z = 0$), so rotating a rigid anisotropic enclosure changes its transport matrix!
- **Live Exp 5 Measurement:** Rotating the 6-patch anisotropic corridor by $37^\circ$ about $(1, 2, 3)$:
  - Arbitrary Duff ONB: $\max |\tilde{S}_{\text{rot}} - \tilde{S}_{\text{id}}| = \mathbf{1.596 \times 10^{-1}}$ (**16% error**).
  - **Patch-anchored tangent frame** (`patchTangentFrame`): $\max |\tilde{S}_{\text{rot}} - \tilde{S}_{\text{id}}| = \mathbf{1.110 \times 10^{-16}}$ (**exact machine-precision invariance**).
- **Anchoring rule per `RadiativePatchKind`:**
  - `rpkQuad`, `rpkDisc`: $\mathbf{t}_0 = \operatorname{rotate}(q_{\text{world}}, (\cos\psi, \sin\psi, 0))$, where $\psi = \texttt{anisoAngle}$.
  - `rpkTriangle`: Material edge $\mathbf{e}_{01} = \mathbf{v}_1 - \mathbf{v}_0$ projected orthogonal to $\hat{\mathbf{n}}$, rotated by $\psi$ around $\hat{\mathbf{n}}$.
  - `rpkSphere`: $\operatorname{rotate}(q_{\text{world}}, (1, 0, 0))$ projected orthogonal to $\hat{\mathbf{n}}$ (rotating by $\psi$ around $\hat{\mathbf{n}}$), with graceful fallback to `vfBuildOnb(nrm)` only if $\|\mathbf{t}_{\text{proj}}\|^2 \le 10^{-18}$ at exact poles.

---

## 3. Angle-Dependent Grazing Fresnel $F(\theta_i)$ & Exact Kirchhoff Thermodynamics

### 3.1 Overflow-Free Unpolarized Physical Fresnel Models

For local incidence cosine $\mu = \cos\theta_i \in [0, 1]$ (macroscopic $\omega_o \cdot \hat{\mathbf{n}}$ for smooth surfaces; microfacet $|\mathbf{d}_{k-1} \cdot \mathbf{m}_k|$ at each micro-bounce $k$):

1. **Constant (`fmkConstant`, default):** $F(\mu) \equiv \rho_s$ (100% bit-identical backward compatibility with Slices 30 & 32).
2. **Exact Unpolarized Dielectric (`fmkDielectric`, real $\eta \ge 1$):**
   $$\mu_t = \sqrt{\max\!\left(0, 1 - \frac{1 - \mu^2}{\eta^2}\right)}, \qquad r_\perp = \frac{\mu - \eta \mu_t}{\mu + \eta \mu_t}, \qquad r_\parallel = \frac{\eta \mu - \mu_t}{\eta \mu + \mu_t}, \qquad F(\mu; \eta) = \frac{1}{2}(r_\perp^2 + r_\parallel^2).$$
   Analytical hemispherical reflectance benchmark (Walsh 1926; Stern 1964; Modest Eq. 3.31):
   $$\bar{\rho}_{hh}(\eta) = \frac{1}{2} + \frac{(\eta-1)(3\eta+1)}{6(\eta+1)^2} + \frac{\eta^2(\eta^2-1)^2}{(\eta^2+1)^3}\ln\!\left(\frac{\eta-1}{\eta+1}\right) - \frac{2\eta^3(\eta^2+2\eta-1)}{(\eta^2+1)(\eta^4-1)} + \frac{8\eta^4(\eta^4+1)}{(\eta^2+1)(\eta^4-1)^2}\ln\eta.$$
3. **Exact Unpolarized Conductor (`fmkConductor`, complex $\tilde{\eta} = \eta + i k$, $\eta > 0, k \ge 0$):**
   - **Trap 3 — Grazing $\tan\theta_i$ Overflow:** Standard textbook formulas write $R_\parallel = R_\perp \frac{(a - \sin\theta_i \tan\theta_i)^2 + b^2}{(a + \sin\theta_i \tan\theta_i)^2 + b^2}$, which evaluates `Inf / Inf = NaN` at grazing $\mu = 0$.
   - **Overflow-Free Form (multiplying numerator and denominator by $\mu^2$):**
     $$A = \sqrt{(\eta^2 - k^2 - \sin^2\theta_i)^2 + 4\eta^2 k^2}, \quad a = \sqrt{\max\!\left(0, \tfrac{1}{2}(A + \eta^2 - k^2 - \sin^2\theta_i)\right)}, \quad b^2 = \max\!\left(0, \tfrac{1}{2}(A - (\eta^2 - k^2 - \sin^2\theta_i))\right)$$
     $$R_\perp = \frac{(a - \mu)^2 + b^2}{(a + \mu)^2 + b^2}, \qquad R_\parallel = R_\perp \cdot \frac{(\mu a - \sin^2\theta_i)^2 + \mu^2 b^2}{(\mu a + \sin^2\theta_i)^2 + \mu^2 b^2}, \qquad F(\mu; \eta, k) = \frac{1}{2}(R_\perp + R_\parallel).$$
     At $\mu = 0$, $R_\perp = R_\parallel = 1$ with zero division by $\mu$; at $k = 0$, it agrees with `fresnelDielectric` to **$2.220 \times 10^{-16}$** across all $\mu \in [0, 1]$ (Exp 1).
4. **Schlick (`fmkSchlick`, $F_0 \in [0, 1]$):** $F(\mu; F_0) = F_0 + (1 - F_0)(1 - \mu)^5$, with exact analytical hemispherical reflectance $\bar{\rho}_{hh}(F_0) = (20 F_0 + 1) / 21$ (verified to $4.163 \times 10^{-17}$ vs. 64-pt Gauss–Legendre in Exp 1).

### 3.2 Exact Kirchhoff Emission & Multiplicative Micro-Walk Fresnel Reciprocity

Inside the Heitz (2016) anisotropic micro-walk, each micro-bounce $k$ reflects off microfacet $\mathbf{m}_k$ at local angle $|\mathbf{d}_{k-1} \cdot \mathbf{m}_k| = |\mathbf{d}_k \cdot \mathbf{m}_k|$, multiplying a continuous deterministic Fresnel survival weight:
$$f_{\text{walk}} = \prod_{k=1}^{K} F(|\mathbf{d}_{k-1} \cdot \mathbf{m}_k|).$$
Because the Heitz (2016) micro-path distribution is time-reversal symmetric and $f_{\text{walk}}$ is identical along forward and reversed micro-paths, the multi-scattering anisotropic Fresnel BRDF satisfies **exact Helmholtz reciprocity** $f_s(\omega_i, \omega_o) = f_s(\omega_o, \omega_i)$ for all $(\alpha_x, \alpha_y, \eta, k)$ (verified in Exp 2 for both GGX and Beckmann at 16:1 anisotropy with steel Fresnel).

- **Trap 2 — Naive Lambertian Emission Breaks Reciprocity & 2nd Law by 24.08%:**
  If a surface reflects with angle-dependent $R_s(\omega)$ while emitting uniformly with constant weight $1 - F(1)$, detailed balance $\varepsilon(\omega) + \rho_{dh}(\omega) = 1$ fails at grazing angles. In Exp 4 (6-patch 3D corridor), naive Lambertian emission creates a **$24.08\%$** raw reciprocity violation!
- **Exact Kirchhoff Solution:**
  Let patch $i$ have substrate absorptivity $\alpha_{\text{sub},i} \in [0, 1]$ (stored in `RadiativePatch.emissivity` when `fresnelKind != fmkConstant`; $\alpha_{\text{sub},i} = 1$ for bare opaque metals/dielectrics, $< 1$ for coated diffuse substrates with albedo $\rho_{d,\text{sub},i} = 1 - \alpha_{\text{sub},i}$).
  1. Launch each cosine-weighted ray $\omega_0$ from patch $i$ with **Kirchhoff initial weight** $w_0 = 1 - R_{s,i}(\omega_0)$:
     - Smooth ($\max(\alpha_x, \alpha_y) \le 10^{-4}$): $w_0 = 1 - F_i(\omega_0 \cdot \hat{\mathbf{n}}_i)$.
     - Rough: run one micro-walk from $\omega_0$ to obtain unbiased $w_0 = 1 - f_{\text{walk},0}$ (continuous weight, much lower variance than Russian roulette).
  2. Accumulate the per-patch traced hemispherical non-specular fraction $\hat{c}_i = \frac{1}{N_{\text{rays}}} \sum_{r=1}^{N_{\text{rays}}} w_{0,r}$.
  3. At each hit $j$, deposit $w \cdot (1 - R_{s,j})$ into $\tilde{S}_{ij}$ and continue with $w \leftarrow w \cdot R_{s,j}$.
  Every ray satisfies exact telescoping conservation $\text{surfDep} + \text{media} + \text{amb} + w_{\text{rem}} = w_0$ to **$5.551 \times 10^{-16}$**, and raw $\tilde{S}_{ij}$ is unbiasedly symmetric ($\mathbb{E}[\tilde{S}_{ij}] = \mathbb{E}[\tilde{S}_{ji}]$).

### 3.3 Exact Invariance of Weighted Sinkhorn–Knopp & Hottel–Gebhart Cholesky

Define the Kirchhoff-normalized specular exchange area and effective hemispherical parameters:
$$S^s_{ij} \equiv \frac{\tilde{S}_{ij}}{\hat{c}_i \hat{c}_j}, \qquad \rho_{s,\text{eff},i} \equiv 1 - \hat{c}_i, \qquad \bar{\varepsilon}_i \equiv \alpha_{\text{sub},i} \hat{c}_i, \qquad \bar{\rho}_{d,i} \equiv (1 - \alpha_{\text{sub},i}) \hat{c}_i = \hat{c}_i - \bar{\varepsilon}_i.$$
Substituting into the existing `projectSpecularWeightedSinkhornZeroAlloc` and `buildSpecularHottelExchangeZeroAlloc` (`rheology.nim`):
- **Weighted Closure:** $\sum_j \hat{c}_j S^s_{ij} + \tilde{R}_i / \hat{c}_i = A_i$ holds **identically** (Exp 4: `maxWCE = 5.218e-14`, `maxRec = 0.000e+00`).
- **SPD Cholesky & Exact Cancellation:** In $W_{ij} = \bar{\varepsilon}_i (S^s_{ij} \bar{\varepsilon}_j + \sum_k S^s_{ik} \bar{\rho}_{d,k} \dots)$, all $\hat{c}_i$ factors cancel identically in both direct-specular and multi-diffuse-bounce terms (and in participating-media $SG_{iz}, SA_i, GG_{zm}$), guaranteeing strict SPD, exact row sum rule $\sum_{j \ne i} W_{ij} + W_{\text{self},i} = A_i \bar{\varepsilon}_i$ (`5.207e-14`), and exact 2nd-Law isothermal equilibrium ($q_i = 0$ to `0.000e+00 W`).
- **Trap 4 — Never Substitute Smooth $\bar{c}_{\text{smooth}}$ for Rough Fresnel Surfaces:**
  Multiple micro-bounces inside rough cavities dramatically increase hemispherical emissivity (Exp 3: smooth steel $\bar{\varepsilon}_{hh} = 0.38087 \to 0.56948$, a **$+49.5\%$** cavity-trapping boost at $\alpha = 1.0$, and **$+27.6\%$** at anisotropic $\alpha_x=0.1, \alpha_y=0.9$). Passing $\bar{c}_{\text{smooth}}$ instead of traced $\hat{c}_i$ into Sinkhorn–Knopp distorts $\tilde{S}_{ij}$ by **$28.62\%$** (Exp 4).

---

## 4. Live Prototype Verification Results (`cycle129_aniso_fresnel_microfacets.nim`)

Compiled and executed across `--mm:arc -msse2`, `--mm:arc -mavx2`, and `--mm:orc -msse2` (`-d:release`):

| Experiment | Gate / Metric | Measured Result |
|---|---|---|
| **EXP 1** | Walsh/Stern closed-form vs 64-pt GL ($n \in \{1.33, 1.5, 2.0, 3.0\}$) | `|err| <= 7.910e-16` (machine precision) |
| **EXP 1** | `max |fresnelDielectric - fresnelConductor(k=0)|` over $\mu \in [0, 1]$ | `2.220e-16` (exact grazing $\mu = 0 \to 1.0$, 0 NaN) |
| **EXP 1** | Schlick $F_0 = 0.04$ exact $(20 F_0 + 1)/21$ vs 64-pt GL | `|err| = 4.163e-17` |
| **EXP 1** | Metallic Brewster dip: Steel ($n=2.8, k=4.0$) / Al-IR ($n=2.0, k=15.0$) | Steel $\min F = 0.580186 @ \mu=0.258$; Al $\min F = 0.881672 @ \mu=0.067$ |
| **EXP 2** | 16:1 Anisotropic normal lobe ($\alpha_x=0.05, \alpha_y=0.80$, 200k rays) | GGX $\operatorname{Var}(y)/\operatorname{Var}(x) = 32.90\times$; Beckmann $100.87\times$; `capHits = 0` |
| **EXP 2** | Anisotropic Helmholtz Reciprocity $A \leftrightarrow B$ ($N = 10^6$, $F=1$ & Steel) | GGX `2.075%` / `1.583%`; Beckmann `1.738%` / `1.787%` (pure $1\sigma$ MC noise) |
| **EXP 3** | Cavity-trapping roughening emissivity boost ($\alpha=0 \to 1.0$) | Glass `0.90822 -> 0.97699 (+7.6%)`; Steel `0.38087 -> 0.56948 (+49.5%)` |
| **EXP 4** | Trap 2 (Naive Lambertian) vs Kirchhoff exact emission (3D corridor) | Raw recip err: `24.08%` (naive) vs `3.73%` (Kirchhoff); `maxTele = 5.551e-16` |
| **EXP 4** | Trap 4 (Smooth $\bar{c}_{\text{smooth}}$ vs traced $\hat{c}_i$ in Sinkhorn) | `28.62%` $\tilde{S}_{ij}$ distortion when using smooth $\bar{c}_{\text{smooth}}$ |
| **EXP 4** | Weighted Sinkhorn + SPD Cholesky + 2nd Law Equilibrium | `iters=46`, `maxWCE=5.218e-14`, `maxRec=0.0`, `sumRule=5.207e-14`, `maxIsoQ=0.0 W`, `sum(q)=-1.455e-11 W` |
| **EXP 5** | Rigid rotation ($37^\circ$ about $(1,2,3)$): Anchored vs Duff ONB | Anchored `1.110e-16` vs Duff ONB `1.596e-01` |
| **EXP 6** | Steady-state heap delta (50x Sinkhorn + Cholesky) & Determinism | `0 B`; bitwise-exact `ARC SSE2 == ARC AVX2 == ORC SSE2` (`0x291ebc7d676c7d02` f64 / `0xb02441c6a1911bb7` f32) |

---

## 5. Proposed Slice 33 Part B API & Numerical Test Gates (Ready for Cycle 130 Pre-Flight)

### Additive Patch & Enclosure Fields (`view_factors.nim` & `universal-view-factor3d-nim` v1.4.0)
- `FresnelModelKind* = enum fmkConstant, fmkDielectric, fmkConductor, fmkSchlick`
- New fields on `RadiativePatch[T]` (all defaulted for 100% backward compatibility with Slices 30–32):
  - `specularRoughnessY*: T = T(-1)` (`<= 0` aliases `specularRoughness`, preserving isotropic behavior)
  - `anisoAngle*: T = T(0)` (in-plane rotation of tangent axis in radians)
  - `fresnelKind*: FresnelModelKind = fmkConstant`
  - `fresnelEta*: T = T(1)`, `fresnelK*: T = T(0)`
- Pre-allocated zero-alloc buffers on `DynamicRadiativeEnclosure[T]`: `cHatBuf*: seq[T]`, `effRhoSBuf*: seq[T]`, `effEpsBuf*: seq[T]`.
- **Fast-path preservation:** When all patches have `fresnelKind == fmkConstant` and `specularRoughnessY <= 0`, keep the exact Slice 32 fast path bit-identical.
- **`enclosureHasSpecular`:** Return `true` if any patch has `specularReflectivity > 0` OR `fresnelKind != fmkConstant`.

### Proposed Verification Gates (to be frozen in Cycle 130)
1. **`FRES-1`:** `fresnelDielectric` vs `fresnelConductor(k=0)` `<= 1e-14` across $\mu \in [0, 1]$ (including $\mu = 0$ NaN-free); Walsh/Stern closed-form & Schlick `(20 F0 + 1)/21` vs 64-pt GL `<= 1e-13`.
2. **`FRES-2`:** Cavity-trapping roughening emissivity boost on rough steel ($\alpha = 0.8$) exceeds smooth $\bar{\varepsilon}_{hh}$ by `> 30%`, and rough glass exceeds smooth Walsh/Stern.
3. **`ANISO-1`:** 16:1 anisotropic normal-incidence lobe ($\alpha_x = 0.05, \alpha_y = 0.80$) exhibits $\operatorname{Var}(y)/\operatorname{Var}(x) > 20\times$ (GGX) and $> 50\times$ (Beckmann) with `capHits == 0`.
4. **`ANISO-2`:** Anisotropic Helmholtz reciprocity $A \leftrightarrow B$ (both $F = 1$ and Steel Fresnel, GGX & Beckmann) `< 3%` at $N = 10^6$.
5. **`CORR-1`:** 3D anisotropic Fresnel corridor enclosure (both `f64` & `f32`, vacuum + participating WSGGM/soot): exact telescoping `maxTele <= 1e-14` (f64) / `1e-5` (f32), Sinkhorn `maxWCE <= 1e-12`, `maxRec <= 1e-14`, SPD Cholesky, exact isothermal 2nd-law equilibrium `maxIsoQ <= 1e-12 W`, and `|sum(q_i)| / sum(|q_i|) <= 1e-13`.
6. **`COV-1`:** Rigid-body $37^\circ$ 3D rotation invariance of anisotropic enclosure `max|W_rot - W_id| <= 1e-13` (f64) / `1e-5` (f32).
7. **`REG-1 / ALLOC-1 / DET-1`:** Slice 30/32 bit-identical regression when `fresnelKind == fmkConstant` & `specularRoughnessY <= 0`; `(0, 0)` steady-state allocs; bitwise `S==T1==T4==T8==ARC SSE2==ARC AVX2==ORC SSE2`.

---

## 6. References
1. **Heitz, E.** (2014). *Understanding the Masking-Shadowing Function in Microfacet-Based BRDFs*. JCGT 3(2), 48–107.
2. **Heitz, E., Hanika, J., d'Eon, E., & Dachsbacher, C.** (2016). *Multiple-Scattering Microfacet BSDFs with the Smith Model*. ACM TOG (SIGGRAPH) 35(4), Art. 58.
3. **Dupuy, J. & Benyoub, A.** (2023). *Sampling Visible GGX Normals with Spherical Caps*. Computer Graphics Forum (HPG) 42(8), e14866.
4. **Born, M. & Wolf, E.** (1999). *Principles of Optics* (7th ed.), §1.5 & §13.4 (Unpolarized dielectric & absorbing-conductor Fresnel equations).
5. **Walsh, J. W. T.** (1926). *The Reflection Factor of a Polished Glass Surface for Diffused Light*. Dept. Sci. Ind. Res. (UK) Tech. Paper No. 2; **Stern, F.** (1964). *Transmission of Isotropic Radiation Across an Interface Between Two Dielectrics*. Applied Optics 3(1), 111–113.
6. **Modest, M. F.** (2013). *Radiative Heat Transfer* (3rd ed.), Ch. 3 (§3.2, Eq. 3.31) & Ch. 5 (Specular–diffuse enclosure exchange).
7. **Howell, J. R., Mengüç, M. P., & Siegel, R.** (2015). *Thermal Radiation Heat Transfer* (6th ed.), Ch. 3 & Ch. 7.
8. **Tang, K. & Buckius, R. O.** (1998). *The Geometric Optics Approximation for Reflection from Two-Dimensional Random Rough Surfaces*. Int. J. Heat Mass Transfer 41(13), 2037–2047 (cavity-trapping emissivity boost).
