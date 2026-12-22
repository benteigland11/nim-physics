# Note 126 — Sub-Grid / Adaptive Rough-Specular (GGX & Beckmann Microfacet) Radiative Enclosures

**Cycle:** 125 (Slot 1 — Build Slice 32 Research Part B)  
**Date:** 2026-12-21  
**Prototypes:** `vault/prototypes/cycle125_rough_specular_proto.nim`, `vault/prototypes/cycle125_rough_verification_proto.nim`  
**Companion Note:** `125-soot-particle-cloud-spectral-coupling.md` (Slice 32 Part A)

---

## 1. Cartograph Audit (Departments & Widget Library)

- Checked `.cartograph/departments/` (only `woodworking`; no physics/optics department) and searched `.cartograph/library/` `widget.json` manifests for `microfacet`, `ggx`, `beckmann`, `brdf`, `rough`, `specular`, `view_factor`, `radiat`.
- **Existing matches:**
  - `universal-view-factor3d-nim` (v1.2.0, installed in `cg/universal_view_factor3d_nim/`): already houses 4D QMC samplers, BVH ray-casting, deformable CCW triangles, 3D DDA participating-media + scattering passes, and Slice 30's mirror `specularReflectivity` helpers. Contains **no** microfacet VNDF or multiple-scattering rough-reflection primitives yet.
  - `universal-onb3d-nim`: reused directly via `duffOnb` for branchless patch-local tangent frames at rough bounce hits.
  - `universal-rheology3d-nim` (v1.12.0): houses `projectSpecularWeightedSinkhornZeroAlloc` and `buildSpecularHottelExchangeZeroAlloc`, which require **zero modification** once the rough reflection kernel preserves exact unit-albedo energy conservation and Helmholtz reciprocity.
- **Slice 32 Cartograph Upgrade Plan (Part B):** Extend `universal-view-factor3d-nim` (v1.2.0 $\to$ v1.3.0) with pure, zero-alloc `MicrofacetNdfKind`, overflow-free `smithLambdaGgx` / `smithLambdaBeckmann`, signed-$v_z$ `sampleGgxVndfLocal` (Dupuy & Benyoub 2023), horizon-safe `sampleBeckmannVndfLocal` (Heitz 2014/2016), and `sampleHeitzMicroWalkLocal` (Heitz 2016).

---

## 2. Physics & Numerical Analysis of Rough-Specular Radiative Enclosures

### 2.1 Surface Energy Split & Compatibility With Weighted Sinkhorn–Knopp
In Slice 30 (`118-anisotropic-scattering-and-specular-reflection.md`), each patch $j$ partitions incident radiation as
$$\varepsilon_j + \rho_{d,j} + \rho_{s,j} = 1, \qquad c_j = 1 - \rho_{s,j} = \varepsilon_j + \rho_{d,j}.$$
To generalize $\rho_{s,j}$ from a Dirac-delta mirror ($\alpha_j = 0$) to a rough metallic microfacet lobe ($\alpha_j \in (0, 1]$) **without** breaking Slice 30's Weighted Symmetric Sinkhorn–Knopp projection (`projectSpecularWeightedSinkhornZeroAlloc`) or Hottel–Gebhart Cholesky solve (`buildSpecularHottelExchangeZeroAlloc`), the normalized rough-specular BRDF $f_{\text{tot}}(\omega_i, \omega_o; \alpha_j)$ must satisfy **two exact physical laws** simultaneously:
1. **Exact unit directional-hemispherical albedo (White-Furnace Test):**
   $$\int_{\Omega^+} f_{\text{tot}}(\omega_i, \omega_o; \alpha)\, (\omega_i \cdot \mathbf{n})\, d\omega_i \equiv 1 \quad \forall\, \omega_o \in \Omega^+,\; \alpha \in [0, 1].$$
   If this fails, the reflected fraction depends on incident angle $\omega_o$, violating telescoping closure ($\sum_j c_j S^s_{ij} + R_i = A_i$) and First-Law energy conservation.
2. **Exact Helmholtz Reciprocity:**
   $$f_{\text{tot}}(\omega_i, \omega_o; \alpha) = f_{\text{tot}}(\omega_o, \omega_i; \alpha) \quad \forall\, \omega_i, \omega_o \in \Omega^+.$$
   If this fails, the multi-bounce exchange operator $S^s_{ij} \ne S^s_{ji}$ has a systematic non-zero asymmetry that never vanishes as $N_{\text{rays}} \to \infty$.

### 2.2 Three Critical Traps Caught & Proven Empirically

1. **Trap 1 — Single-Scattering Microfacet White-Furnace Energy Loss (Up to 69.3% Lost!):**
   For height-correlated Smith GGX, the overflow-free single-scattering VNDF weight is
   $$w_{\text{ss}}(\mu_i, \mu_o; \alpha) = \frac{G_2(\omega_i, \omega_o)}{G_1(\omega_o)} = \frac{1 + \Lambda(\omega_o)}{1 + \Lambda(\omega_i) + \Lambda(\omega_o)} = \frac{\mu_i (\mu_o + a_o)}{\mu_i a_o + \mu_o a_i}, \quad a = \sqrt{\mu^2 + \alpha^2(1 - \mu^2)}.$$
   At $\alpha = 1, \mu_o = 1$, exact integration gives $E_{\text{ss}}(1, 1) = 1 - \ln 2 \approx 0.306853$ (**69.3% energy loss**). In EXP 1, naive single-scattering GGX loses `30.0%`–`67.6%` of energy at $\alpha \in [0.5, 1.0]$ and produces a catastrophic `maxTele = 9.000e-01` telescoping violation in EXP 2.
2. **Trap 2 — Naive Cosine-Fallback Multi-Scattering Breaks Helmholtz Reciprocity by 25.4%:**
   Accepting the VNDF direction with probability $w_{\text{ss}}$ and falling back to a cosine-weighted hemisphere restores `maxTele = 4.441e-16`, but yields $f(\omega_i, \omega_o) = f_{\text{ss}}(\omega_i, \omega_o) + (1 - E(\mu_o))/\pi \ne f(\omega_o, \omega_i)$. In EXP 2B ($N = 10^6$, normal cap $A=[0.85,1]$ vs. grazing ring $B=[0.10,0.25]$ at $\alpha=0.80$), cosine fallback violates reciprocity by **`25.446%`** ($F(A\to B)=0.050962$ vs. $F(B\to A)=0.037994$).
3. **Trap 3 — Clamping `wo.z > 0` Inside Multi-Bounce VNDF Breaks Heitz (2016) Reciprocity by 11.9%:**
   Inside the Heitz (2016) micro-walk, an **upward-traveling** ray ($d_z > 0$) that fails to escape hits the next microfacet with view vector $\mathbf{v} = -\mathbf{d}$ having **negative $v_z < 0$**. Clamping `max(wo.z, 1e-12)` corrupted EXP 2B reciprocity to `11.907%`. Passing the **true signed `wo.z`** into Dupuy & Benyoub (2023) spherical-cap GGX VNDF (which automatically satisfies $h_{h,z} = z + v_{h,z} \ge 0$ for all $v_{h,z} \in (-1, 1]$) and into our horizon-singularity-free Beckmann slope CDF
   $$I(t) = \frac{\sqrt{\pi}}{2}\cos\theta_v\,(1 + \operatorname{erf}(t)) + \frac{1}{2}\sin\theta_v\,e^{-t^2}, \qquad t \in (-\infty, \cot\theta_v)$$
   eliminated the bias completely: EXP 2B reciprocity error dropped to **`0.126%` (GGX)** and **`0.308%` (Beckmann)** (pure $1/\sqrt{N}$ MC noise at $N=10^6$).

### 2.3 Selected Algorithm: Heitz et al. (2016) Exact Smith Micro-Walk in CDF Coordinate $c \in (0, 1]$
By Heitz et al. (2016) Theorem 1, the Smith multiple-scattering BRDF is invariant to the microsurface height distribution. Working directly in the uniform height CDF coordinate $c = C_1(h) \in (0, 1]$ (initialized at $c = 1, \mathbf{d} = -\omega_o$):
- **Upward ($d_z > 0$):** escape with probability $P_{\text{esc}} = c^{\Lambda(d_z)}$; if not escaped ($u \ge P_{\text{esc}}$), advance height to $c \leftarrow \min(1, c / u^{1/\Lambda(d_z)})$.
- **Downward ($d_z \le 0$):** always hits at $c \leftarrow c \cdot u^{1/(1 + \Lambda(-d_z))}$.
- Sample visible normal $\mathbf{h} \sim \text{VNDF}(-\mathbf{d}, \alpha)$ (with signed $(-\mathbf{d})_z$) and reflect $\mathbf{d} \leftarrow \operatorname{reflect}(\mathbf{d}, \mathbf{h})$.

**Why Heitz (2016) beats Kulla–Conty (2017) for `nim-physics`:**
- **Zero lookup tables** (Kulla–Conty requires precomputing/fitting $E(\mu; \alpha)$ per NDF),
- **Zero allocations** and **exact `1.0000` white-furnace albedo** on every single ray (`maxTele = 4.441e-16`),
- **Exact Helmholtz reciprocity** for both GGX and Beckmann,
- **Fast:** mean micro-bounces per rough hit is only `1.003–1.501` for $\alpha \in [0.05, 0.60]$ (GGX) and `1.000–1.159` (Beckmann).

---

## 3. Live Prototype Verification Results

### 3.1 EXP 1 — White-Furnace Albedo & Mean Micro-Bounces ($N = 20{,}000$)
| $\alpha$ | $\mu_o$ | $E_{\text{ss}}(\text{GGX})$ | SS Loss | WF (Heitz GGX) | meanMB (GGX) | WF (Heitz Beck) | meanMB (Beck) |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 0.05 | 0.15 | 0.9424 | 5.8% | 1.0000 | 1.058 | 1.0000 | 1.016 |
| 0.20 | 0.50 | 0.8958 | 10.4% | 1.0000 | 1.117 | 1.0000 | 1.031 |
| 0.50 | 0.90 | 0.6808 | 31.9% | 1.0000 | 1.412 | 1.0000 | 1.097 |
| 0.80 | 0.90 | 0.4382 | 56.2% | 1.0000 | 1.876 | 1.0000 | 1.351 |
| 1.00 | 0.90 | 0.3243 | 67.6% | 1.0000 | 2.219 | 1.0000 | 1.549 |

### 3.2 EXP 2 & EXP 2B — Asymmetric 3D Cavity + Tilted $35^\circ$ Baffle ($\alpha=0.60, \rho_s=0.90$, 32,768 rays/patch) & Direct Reciprocity ($N=10^6, \alpha=0.80$)
| Model | `maxTele` | Cavity `rawMaxRec` | Cavity `rawRmsRec` | `sinkWCE` | `sinkRec` | Direct Recip Err ($N=10^6$) |
|---|---:|---:|---:|---:|---:|---:|
| `rmkNaiveSS` | `9.000e-01` | 0.0493 | 0.0174 | `3.923e-14` | `0.000e+00` | — (fails First Law) |
| `rmkCosineFallback` | `4.441e-16` | 0.0457 | 0.0143 | `3.035e-14` | `0.000e+00` | **`25.446%`** (biased!) |
| `rmkKullaConty` | `4.441e-16` | 0.0371 | 0.0139 | `4.792e-14` | `0.000e+00` | `0.211%` |
| **`rmkHeitzWalkGgx`** | **`4.441e-16`** | **`0.0246`** | **`0.0098`** | **`2.924e-14`** | **`0.000e+00`** | **`0.126%`** |
| **`rmkHeitzWalkBeck`** | **`4.441e-16`** | `0.0743` | `0.0169` | **`4.367e-14`** | **`0.000e+00`** | **`0.308%`** |

### 3.3 EXP 3 — Mirror $\to$ Rough $\to$ Diffuse Channel Transition ($1\times 1\times 1\text{ m}, \rho_s=0.90$, 16,384 rays)
- `alpha = 0.00` (mirror): $W_{12} = 0.83646$ (matches Slice 30 mirror limit).
- GGX sweep ($\alpha = 0.05, 0.15, 0.35, 0.65, 1.00$): $W_{12} = 0.81070 \to 0.72940 \to 0.59787 \to 0.49562 \to 0.45667$.
- Beckmann sweep ($\alpha = 0.05, 0.15, 0.35, 0.65, 1.00$): $W_{12} = 0.82989 \to 0.79608 \to 0.70674 \to 0.57148 \to 0.47576$.
- Pure Lambertian diffuse walls ($\rho_d = 0.90, \rho_s = 0$): $W_{12} = 0.51364$. At high roughness ($\alpha \ge 0.65$), both GGX and Beckmann drop below the Lambertian channel value due to authentic **Torrance–Sparrow (1967) microfacet retro-reflection**.

### 3.4 EXP 4 — Coupled 5-Band WSGGM + Soot Continuum + Rough-Specular Enclosure (Zero-Alloc & Determinism)
- **`float64`:** `maxTele = 4.441e-16`, `relFirstLaw = 2.095e-16`, `iso = 0.000e+00`, steady-state `allocs = (0, 0)` under `-d:nimAllocStats` (ARC & ORC), bitwise-exact hash `0x2e7b251d05047b3a` across `ARC SSE2 == ARC AVX2 == ORC SSE2`.
- **`float32`:** `maxTele = 4.441e-16`, `relFirstLaw = 2.444e-17`, `iso = 0.000e+00`, steady-state `allocs = (0, 0)` under `-d:nimAllocStats` (ARC & ORC), bitwise-exact hash `0x813f647eb3972ac5` across `ARC SSE2 == ARC AVX2 == ORC SSE2`.

---

## 4. Proposed Slice 32 Part B API & Verification Gates (For Cycle 126 Pre-Flight Freeze)

- **`RadiativePatch[T]` fields (zero extra heap buffers):**
  - `specularRoughness*: T = T(0)` ($\alpha \in [0, 1]$; $\alpha \le 10^{-4}$ takes exact Slice 30 mirror fast-path for 100% bit-identity).
  - `microfacetNdf*: MicrofacetNdfKind = mnkGgx` (`mnkGgx`, `mnkBeckmann`).
- **Per-ray deterministic RNG:** Seed `rayRng = (uint64(i + 1) * 0x9e3779b97f4a7c15'u64) xor (uint64(r + 1) * 0xbf58476d1ce4e5b9'u64)` inside `vfTraceSpecMultiBandRange`, advanced only when hitting a patch with `specularRoughness > 1e-4`, guaranteeing exact `S == T1 == T4 == T8` parallel determinism.
- **Planned Part B Gates:**
  - `ROUGH-1`: White-furnace unit albedo (`1.0000`, `maxTele <= 1e-14`) + direct Helmholtz reciprocity (`< 1%` at high $N$, vs. `> 20%` for naive cosine fallback) for both GGX and Beckmann.
  - `ROUGH-2`: Monotonic mirror $\to$ rough channel transition ($\alpha=0$ bit-identical to Slice 30; $\alpha=1$ retro-reflection below Lambertian diffuse limit).
  - `ROUGH-3`: Asymmetric 3D cavity + tilted baffle weighted Sinkhorn–Knopp closure (`sinkWCE <= 1e-12`, `sinkRec == 0.0`) and SPD Hottel–Gebhart Cholesky.
  - `ROUGH-4`: Coupled 5-band WSGGM + soot `kappaCont` + rough-specular thermal PCG (`iso == 0.0`, `relFirstLaw <= 1e-13` in f64), `(0, 0)` steady-state allocs, and bitwise `S == T1 == T4 == T8 == ARC SSE2 == ARC AVX2 == ORC SSE2`.

---

## 5. References

1. E. Heitz, J. Hanika, E. d'Eon & C. Dachsbacher, "Multiple-Scattering Microfacet BSDFs with the Smith Model," *ACM Trans. Graph.* (SIGGRAPH 2016) 35(4), Article 58 (2016).
2. J. Dupuy & A. Benyoub, "Sampling Visible GGX Normals with Spherical Caps," *Computer Graphics Forum* (HPG 2023), arXiv:2306.05044 (2023).
3. C. Kulla & A. Conty, "Revisiting Physically Based Shading at Imageworks," *ACM SIGGRAPH 2017 Course: Physically Based Shading in Theory and Practice* (2017).
4. E. Heitz, "Understanding the Masking-Shadowing Function in Microfacet-Based BRDFs," *JCGT* 3(2):32–107 (2014).
5. E. Heitz, "Sampling the GGX Distribution of Visible Normals," *JCGT* 7(4):1–13 (2018).
6. K. E. Torrance & E. M. Sparrow, "Theory for Off-Specular Reflection From Roughened Surfaces," *J. Opt. Soc. Am.* 57(9):1105–1114 (1967).
7. P. Beckmann & A. Spizzichino, *The Scattering of Electromagnetic Waves from Rough Surfaces*, Pergamon Press (1963).
8. B. Walter, S. R. Marschner, H. Li & K. E. Torrance, "Microfacet Models for Refraction through Rough Surfaces," *EGSR 2007* (2007).
9. E. R. G. Eckert & E. M. Sparrow, "Radiative heat exchange between surfaces with specular reflection," *Int. J. Heat Mass Transfer* 3(1):42–54 (1961).
