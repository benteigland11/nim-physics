# Note 118 — Cycle 117 (Slot 1): Anisotropic Scattering (Delta-Eddington / Transport P1) & Specular–Diffuse Surface Reflection in Dynamic BVH Enclosures

**Date:** 2026-12-21  
**Cycle / Slot:** Cycle 117 (Slot 1 — Build Slice 30 Research Part B)  
**Target Build Slice:** Build Slice 30 (Cycle 119)  
**Live Prototype:** `vault/prototypes/cycle117_anisotropic_specular_proto.nim` (compiles against live `src/nim_physics`: `view_factors.nim` BVH patches, `raycastNoAlloc`, `VoxelMediaGrid`, `absorptanceSafe`, `evalRosselandRadConductivity`)

---

## 1. Problem Statement & Motivation

Note 117 (Cycle 116) added $J+1$-band WSGGM non-gray participating radiation on top of the diffuse-gray Hottel–Gebhart / P1 machinery of Slices 28–29. Two physically common effects are still missing:

1. **Specular–diffuse surfaces.** Polished metallic baffles, mirror liners and foil shields reflect a large specular (mirror-like) component $\rho_s$. Treating them as diffuse ($\rho_s = 0$) changes which surfaces exchange energy: in the prototype mirror-sidewall box the bottom→top exchange rises from the diffuse direct view factor `0.415253` to `0.910542` (sides $\rho_s = 0.9$) and to `1.000000` (perfect mirror sides).
2. **Anisotropic scattering.** Droplet, steam and aerosol clouds scatter strongly forward ($g \approx 0.7\dots0.85$). The P1 diffusion coefficient depends on the *transport* extinction $\beta_{\mathrm{tr}} = \kappa_a + (1-g)\sigma_s$, not on $\kappa_a + \sigma_s$.

Both must be added without breaking the deterministic, zero-steady-state-allocation, strictly SPD monolithic thermal PCG.

---

## 2. Literature & Citations

1. **Eckert, E. R. G., & Sparrow, E. M. (1961).** *Radiative heat exchange between surfaces with specular reflection.* Int. J. Heat Mass Transfer 3(1), 42–54. (`doi:10.1016/0017-9310(61)90004-7`) — image method and specular exchange factors.
2. **Sparrow, E. M., Eckert, E. R. G., & Jonsson, V. K. (1962).** *An enclosure theory for radiative exchange between specularly and diffusely reflecting surfaces.* ASME J. Heat Transfer 84(4), 294–299. — enclosure theory for mixed specular/diffuse surfaces (mirror-wall channels).
3. **Sparrow, E. M., & Lin, S. L. (1965).** *Radiation heat transfer at a surface having both specular and diffuse reflectance components.* Int. J. Heat Mass Transfer 8(5), 769–779. — surfaces with both $\rho_s$ and $\rho_d$.
4. **Modest, M. F. (2013).** *Radiative Heat Transfer* (3rd ed.), Ch. 5–6 (specular exchange factors, image method) and Ch. 12 & 16 (scattering phase functions, P1, scaling approximations). Academic Press. (Chapter numbering as specified in the research scope; not independently re-verified.)
5. **Howell, J. R.** *A Catalog of Radiation Heat Transfer Configuration Factors*, configuration C-11 (identical, parallel, directly opposed rectangles), verified on thermalradiation.net.
6. **Henyey, L. G., & Greenstein, J. L. (1941).** *Diffuse radiation in the Galaxy.* Astrophysical Journal 93, 70–83. — the Henyey–Greenstein phase function.
7. **Joseph, J. H., Wiscombe, W. J., & Weinman, J. A. (1976).** *The Delta-Eddington Approximation for Radiative Flux Transfer.* J. Atmos. Sci. 33(12), 2452–2459.

---
## 3. Specular–Diffuse Exchange Factors

### 3.1 Surface split
$$\varepsilon_i + \rho_{d,i} + \rho_{s,i} = 1$$
Emission $\varepsilon_i$ and diffuse reflection $\rho_{d,i}$ leave a surface diffusely (cosine-distributed); $\rho_{s,i}$ is reflected in the mirror direction. The **diffuse radiosity** (the only diffuse source) is
$$J_{d,i} = \varepsilon_i E_{b,i} + \rho_{d,i} H_i .$$

### 3.2 Incidence-weighted specular exchange factor
$F^s_{ij}$ is the **incident** energy on $j$ (direct + all specular chains) per unit diffuse energy leaving $i$, with the specular weight attenuated by $\rho_{s,k}$ at every intermediate specular hit $k$. In the ray chain the weight is updated deterministically as $w \leftarrow w\,\rho_{s,k}$ (no Russian roulette), and the **incident** weight $w$ is accumulated at every hit.

Properties (verified in EXP A):
- **Reciprocity:** $A_i F^s_{ij} = A_j F^s_{ji}$.
- **Weighted closure:** $\sum_j (1-\rho_{s,j}) F^s_{ij} + \sum_m \alpha_{im} + F^s_{i,\mathrm{amb}} = 1$, where $\alpha_{im}$ is the fraction absorbed by gas zone $m$. The unweighted sum $\sum_j F^s_{ij}$ exceeds 1 because one ray is *incident* on several surfaces (prototype: unweighted row-0 sum exceeds 1 by `9.497e-01` for $\rho_s = 0.9$ sides).
- **Radiosity system:** $H_i = \sum_j F^s_{ij} J_{d,j} + \text{(gas emission)}$, giving
$$\big(I - \mathrm{diag}(\rho_d)\,F^s\big) J_d = E_{\mathrm{emit}} + \dots$$
  (The research scope writes $I - F^s\,\mathrm{diag}(\rho_d)$; with row index = receiving surface, the factor $\rho_{d,i}$ multiplies row $i$, i.e. $\mathrm{diag}(\rho_d) F^s$. The two differ by transposition; the prototype uses the row form.)
- **Isothermal check:** at equilibrium $H_i = E_b$ and $J_{d,i} = (\varepsilon_i + \rho_{d,i}) E_b = (1-\rho_{s,i}) E_b$, so $H_i = E_b \sum_j (1-\rho_{s,j}) F^s_{ij} = E_b$ exactly by weighted closure.

### 3.3 Naive terminating-only accumulation breaks reciprocity
Accumulating $(1-\rho_{s,j})\,w$ at each hit ("terminating" bookkeeping) satisfies the plain closure $\sum_j F_{ij} = 1$ but **not** reciprocity whenever $\rho_{s,i}\neq\rho_{s,j}$: the factor $(1-\rho_{s,j})$ is attached to the receiver while the reverse path carries $(1-\rho_{s,i})$.

| Convention (EXP A, 65,536 rays/patch) | reciprocity $\max|A_iF_{ij}-A_jF_{ji}|$ | closure |
|---|---|---|
| incidence, asymmetric $\rho_s$ (bottom 0.3, x-walls 0.9, y-walls 0.5) | `3.226e-04` | weighted `5.351e-14` |
| terminating, same asymmetric $\rho_s$ | `2.279e-01` (worst pair (0,1): `0.75975` vs `0.53188`) | plain `9.637e-14` |
| terminating, symmetric mixed sides | `2.013e-01` | — |

Even the symmetric mixed case fails with terminating bookkeeping because the diffuse ends ($\rho_s = 0$) and specular sides ($\rho_s = 0.9$) differ.

### 3.4 Deterministic chains, truncation and pure mirrors
- Chains run until the residual specular weight drops below `1e-13` (hard safety cap `100000` bounces). Weight attenuation is deterministic.
- **Trap (drop at $D_{\max}$):** discarding the residual loses energy: weighted-closure deficit `1.367e-01` ($D_{\max}=2$), `4.614e-02` ($8$), `1.306e-02` ($32$) for perfect-mirror sides; for $\rho_s=0.9$: `9.967e-02`, `1.788e-02`, `4.036e-04`.
- **Trap (dump residual on last hit at $D_{\max}$):** reciprocity violation `1.904e-02` / `3.784e-03` / `2.991e-03` (pure mirrors) and bottom→top $F^s$ `0.93103` at $D_{\max}=2$ vs `1.000000` converged.
- **Cure:** extend deterministically past $D_{\max}$ until the weight cutoff; weighted closure `0.000e+00` (pure mirrors) and `1.179e-13` ($\rho_s=0.9$), $F^s_{bt} = 1.000000$ / `0.910388`.
- **Pure-mirror subtlety (new finding):** with perfect mirror *side* walls, chains launched *from a side wall* can be nearly horizontal. The number of side-wall hits before reaching an end grows as $1/|d_z|$, and emission from a vertical wall does not suppress small $|d_z|$ by the cosine factor (the cosine is relative to the horizontal normal). Hence the **mirror↔mirror incidence factors diverge logarithmically**: the Monte-Carlo estimate grows with ray count (`F23` = `1.35840`, `1.44446`, `1.51599`, `1.69587`, `1.89643` for $N = 4096 \dots 1048576$), and reciprocity among mirror pairs does not converge (`1.064e-01` at 65,536 rays). Bottom→mirror stays finite (`F02 ≈ 0.25`) because cosine emission from the bottom suppresses grazing rays. At $\rho_s = 0.999$ the same factors converge (reciprocity `8.123e-04` at 1,048,576 rays). A perfect mirror has $\varepsilon = \rho_d = 0$, so $J_d = 0$ and its column never enters the radiosity system; the Slice 30 implementation must **exclude perfect-mirror columns ($J_d = 0$) from $H_i = \sum_j F^s_{ij}J_{d,j}$** (skip, do not multiply $\infty \times 0$) and must not use mirror↔mirror incidence entries. Weighted quantities $(1-\rho_{s,j})F^s_{ij}$ stay finite (pure-mirror weighted closure `0.000e+00`).
- **Origin offset:** offsets $0$, $10^{-9}$, $10^{-7}$, $10^{-5}$ ($\times\sqrt{A}$) give identical $F^s_{bt} = 0.910388$ with zero escape; $10^{-3}$ gives `0.910540`; $10^{-2}$ gives `0.911973` and reciprocity `4.743e-03`. Self-intersection did not appear even at zero offset in this axis-aligned box (the intersector rejects $t \le 0$), but the live default ($10^{-7}$ absolute for f64, $10^{-4}$ for f32) is retained; large offsets bias results.

### 3.5 Analytic verification (image method, mirror-wall box $1\times1\times0.5$)
Bottom→top exchange with specular side walls = $\sum_{m,n} \rho_x^{|m|}\rho_y^{|n|} F_{\text{bottom}\to\text{image}(m,n)}$; images evaluated with 16-point Gauss–Legendre tensor quadrature (direct term `0.415253284` vs Howell C-11 `0.415253284`, diff `1.06e-13`).

| Case | Prototype QMC (65,536 rays) | Reference | Error |
|---|---|---|---|
| all diffuse, f64 | `0.415131` | C-11 `0.415253` | `1.227e-04` |
| all diffuse, f32 | `0.415222` | C-11 `0.415253` | `3.112e-05` |
| sides $\rho_s=0.9$, f64 | `0.910530` | image `0.910542` | `1.248e-05` |
| sides $\rho_s=0.9$, f32 | `0.910548` | image `0.910542` | `6.196e-06` |
| perfect mirror sides, f64 | `1.000000` | image (N=256) `0.999997`, limit 1 | `3.109e-06` |
| asymmetric ($\rho_x=0.9$, $\rho_y=0.5$, bottom $\rho_s=0.3$), f64 | `0.759749` | image `0.759867` | `1.178e-04` |

(The interrupted WIP compared the $\rho_s=0.9$ result against an unattenuated perfect-mirror image sum, `0.983211`, which is why it reported a `7.271e-02` "error"; the attenuated image sum is the correct reference.) With $\rho_s = 0$ the chain reduces exactly to the diffuse view factor (same rays, no continuation).

### 3.6 Participating media
Each chain segment is marched with a single-pass multi-band Amanatides–Woo DDA. The beam is attenuated by the extinction $\beta = \kappa_a + \sigma_s$; the removed energy is split $\kappa_a/\beta$ (absorbed, heats the gas) and $\sigma_s/\beta$ (out-scattered into the scattered channel). Weighted closure including the scattered channel, pure-mirror side walls, 16,384 rays (f64):

| Band | closure incl. scattered channel | closure if scattered energy dropped | reciprocity | mean gas absorbed | mean out-scattered |
|---|---|---|---|---|---|
| vacuum | `0.000e+00` | `0.000e+00` | `2.637e-01` (mirror divergence, vacuum) | `0.0000` | `0.0000` |
| $\kappa_a=0.2,\ \sigma_s=0.8$ | `5.107e-15` | `4.454e-01` | `6.830e-04` | `0.1023` | `0.4091` |
| $\kappa_a=0,\ \sigma_s=1.5$ (pure scattering) | `4.885e-15` | `6.905e-01` | `4.570e-04` | `0.0000` | `0.6204` |

Pure scattering deposits **zero** energy in the gas, so the gas temperature stays decoupled.

### 3.7 Symmetric Gebhart–Eckert–Sparrow total exchange matrix
For each band the prototype solves the radiosity system for unit emission of each node (dense Gauss elimination, fixed-size arrays) and forms $W_{pq}$ = energy absorbed by $p$ per unit blackbody emissive power of $q$, symmetrized as $\tfrac12(W_{pq}+W_{qp})$. Net heat loss of node $p$ is $\sum_{q\ne p} W_{pq}\big(E_p - E_q\big)$.

**Trap found:** $\sum_{q\ne p} W_{pq} \neq \varepsilon_p A_p$ in general, because part of a node's own emission returns to it after diffuse (and specular) reflections and is re-absorbed ($A_{\mathrm{self},p}$). The correct isothermal balance is $\varepsilon_p A_p - A_{\mathrm{self},p} = \sum_{q\ne p} W_{pq}$. Measured balance residual `1.543e-03`, `1.355e-03`, `5.449e-04`, `3.122e-04` for bands 0–3 (QMC noise level). Direct radiosity net powers and pairwise $W$ net powers agree closely on surfaces and gas zones (checked with P1 off).

Gas zones: energy absorbed by zone $m$ is $\sum_i \overline{S_iG_m} J_{d,i}$; gas emission coefficient $C_m = \sum_i \overline{S_iG_m}(1-\rho_{s,i})$; gas→surface exchange uses the same $\overline{S_iG_m}$ (reciprocity).

---
## 4. Anisotropic Scattering

### 4.1 Scaling
Henyey–Greenstein asymmetry $g\in(-1,1)$. Transport approximation:
$$\sigma_s^{*} = (1-g)\sigma_s,\qquad \beta_{\mathrm{tr}} = \kappa_a + (1-g)\sigma_s .$$
Delta-Eddington (Joseph et al. 1976): $f = g^2$, $\sigma_s' = (1-f)\sigma_s$, $g' = g/(1+g)$, $\tau' = (1-\omega f)\tau$, $\omega' = (1-f)\omega/(1-\omega f)$. Identity:
$$(1-g')(1-g^2) = 1-g \;\Rightarrow\; \kappa_a + (1-g')\sigma_s' = \kappa_a + (1-g)\sigma_s .$$
Prototype max identity error `1.110e-16`. For $g=0.85$, $\omega = 0.9$: $f = 0.7225$, $\tau$-scale `0.3498`, $\omega' = 0.7141$, $g' = 0.4595$, $\beta_{\mathrm{tr}} = 0.2350$.

### 4.2 Transport P1 conductivity
$$k_{\mathrm{rad}} = \frac{16\sigma T^3}{3\beta_{\mathrm{tr}}},\qquad \beta_{\mathrm{tr}} = \kappa_a+(1-g)\sigma_s .$$
At $\kappa_a = 0$: $k_{\mathrm{rad}}(g)/k_{\mathrm{rad}}(0) = 1/(1-g)$: `3.3333` ($g=0.7$), `6.6667` ($g=0.85$), `0.6667` ($g=-0.5$). So using raw $\kappa_a+\sigma_s$ underpredicts the conductivity by $6.67\times$ for $g=0.85$. **The flux error is smaller in finite slabs** because of boundary resistance: for the pure-scattering P1 slab $q = 4(E_{b1}-E_{b2})/(4 + 3\beta_{\mathrm{tr}}L)$, the underprediction factor from ignoring $g$ is `1.0630` ($\tau_s=0.1$), `1.5730` ($1$), `4.0000` ($10$), `6.2041` ($100$), approaching $6.6667$ only when optically thick.

### 4.3 Benchmarks (EXP B)
- $g\to 1$ transparent limit: $q = 283518.508311$ vs $E_{b1}-E_{b2} = 283518.720950$, rel diff `7.500e-07` ($g = 0.999999$).
- Pure-scattering slab ($\kappa_a = 0$): $|q(0)-q(L)| = 0.000e+00$ for $g = -0.5, 0, 0.85$ — the gas is adiabatic and decoupled while flux passes through.
- Absorbing/scattering slab $\kappa_a = 0.4$, $\sigma_s = 1.6$: gas net absorption $q(0)-q(L)$ = `103850.1286` ($g=-0.5$), `108613.8100` ($g=0$), `118207.0537` ($g=0.85$) W/m².
- Finite-volume P1 slab ($n=200$) vs closed form: rel err `6.659e-06`, `4.332e-06`, `9.288e-07`.
- Multi-band DDA beam split: $T + \text{absorbed} + \text{out-scattered} = 1$ to `2.220e-16`; beam transmittance equals $e^{-\beta L}$ independent of $g$ (collimated extinction uses $\kappa_a+\sigma_s$; only the diffuse/transport channel uses $\beta_{\mathrm{tr}}$).
- Droplet plume ($\tau_{\mathrm{ext}} = 2$, $\omega = 0.95$): collimated transmittance `0.13534` for all $g$; diffuse P1 slab flux `0.77595` ($g=0.85$), `0.40000` ($g=0$), `0.31128` ($g=-0.5$); transport optical depth `0.3850`, `2.0000`, `2.9500`.

The "two-stream / Delta-Eddington vs exact" comparison requested in the scope was **not** performed against an independent exact discrete-ordinates solution; the slab checks above compare the finite-volume P1/transport solution against the closed-form P1 solution.

### 4.4 Scope limitation (honest)
In the coupled prototype, direct specular-chain exchange through the gas is attenuated by **absorption $\kappa_a$ only**; scattering enters through the transport P1 gas–gas link ($\beta_{\mathrm{tr}}$). Out-scattering from the direct beam and its return to surfaces as diffuse scattered radiation is **not** redistributed in EXP C. The beam-split bookkeeping of §3.6/§4.3 shows the scattered channel is tracked exactly, but coupling it back into the surface/gas exchange is left for the pre-flight spec (Cycle 118).

---

## 5. Coupled Multi-Band WSGGM + Specular-Diffuse BVH + Transport P1 (EXP C)

Setup: closed box $1\times1\times0.5$ (6 patches; bottom $\varepsilon=0.8$, top $\varepsilon=0.6$, sides $\varepsilon=0.05$, $\rho_s=0.9$), two gas zones, Smith 1982 `H2O1Atm` WSGGM ($P_{wc}=0.3$ atm), $\sigma_s = 0.4$ per absorbing band, $g = 0.85$, 16,384 rays/patch, 40 transient steps of $dt = 0.5$ plus 20 steady-state steps, Cycle 116 Positive-Majorant Picard + Jacobi-PCG, fixed-size arrays.

| Metric | f64 | f32 |
|---|---|---|
| Per-band specular-chain weighted closure (surfaces + gas) | `1.179e-13` … `1.776e-15` | `1.179e-13` … `1.332e-15` |
| Per-band reciprocity violation | `1.579e-03` … `2.329e-04` | `1.562e-03` … `2.329e-04` |
| $W$ symmetry violation | `0.00e+00` | `0.00e+00` |
| Isothermal balance residual (bands 0–3) | `1.543e-03` / `1.355e-03` / `5.449e-04` / `3.122e-04` | `1.490e-03` / `1.308e-03` / `5.331e-04` / `3.122e-04` |
| Final $T$ (bottom, top, sides×4, gas×2) | `1350.57 1343.93 1226.53 1226.59 1226.59 1226.55 1347.70 1347.30` | `1350.57 1343.93 1226.53 1226.59 1226.58 1226.54 1347.70 1347.30` |
| Total energy drift over 40 steps | `5.674e-13` | `5.673e-13` |
| Max per-step `relFirstLaw` | `5.933e-14` | `5.933e-14` |
| Picard / PCG iterations (total), non-monotone hits | `284` / `981`, `nonMono=7370` | same |
| SPD (Cholesky) on every Picard matrix | true | true |
| Isothermal 1500 K max $|\Delta T|$ / residual | `0.000e+00` / `0.000e+00` | `0.000e+00` / `0.000e+00` |
| Steady-state heap allocations (20 steps, `-d:nimAllocStats`) | `(allocCount: 0, deallocCount: 0)` | `(allocCount: 0, deallocCount: 0)` |
| State hash | `0xcc6d318254230c1b` | `0x682aaa5ac85d7758` |

The four builds ARC+SSE2, ARC+AVX2 (`-march=native`), ORC+SSE2, ORC+AVX2 (all `-d:release -d:nimAllocStats --passC:"-ffp-contract=off"`) produced **byte-identical output files** (same md5), hence identical hashes for both precisions. The thermal solve accumulates in `float64` even when geometry is `float32`, which is why the f32 First-Law residual is at the f64 level. `nonMono=7370` shows the Cycle 116 positive-majorant split is exercised heavily and SPD is preserved.

P1 gas–gas weights (flux-limited $W_{\lim} = W_{\text{raw}} A/(W_{\text{raw}}+A)$): band 1 $\beta_{\mathrm{tr}} = 0.1949$, $W_{\text{raw}} = 6.84182$, $W_{\lim} = 0.87248$; band 2 `2.1939`, `0.60775`, `0.37801`; band 3 `35.9700`, `0.03707`, `0.03574`.

---

## 6. Traps Caught & Solved

1. **Terminating-only bookkeeping** breaks reciprocity (`2.279e-01`) → use incidence weighting.
2. **Wrong reference in WIP:** unattenuated image sum compared with $\rho_s = 0.9$ → use $\rho^{|m|+|n|}$ attenuation.
3. **Depth truncation** loses energy (drop) or damages reciprocity (dump) → deterministic extension to weight cutoff.
4. **Perfect-mirror divergence** of mirror↔mirror incidence factors → exclude $J_d = 0$ columns.
5. **Self-absorption of returned emission** makes $\sum_{q\ne p}W_{pq}\ne \varepsilon_pA_p$ → balance includes $A_{\mathrm{self}}$.
6. **Scattered energy dropped** from participating chains breaks closure (`4.454e-01`, `6.905e-01`) → track out-scattered channel.
7. **Ignoring $g$** in P1 underpredicts conductivity by $1/(1-g)$.

---

## 7. Cartograph Audit & Slice 30 Part B Widget Plan

- `.cartograph/departments/` contains only `woodworking` (no physics department).
- Versions on disk (`widget.json`): `universal-view-factor3d-nim` **1.1.0**, `universal-rheology3d-nim` **1.10.0**, `universal-pbf-fluid3d-nim` **1.12.0**, `universal-fluid-coupling3d-nim` **1.12.0**, `universal-onb3d-nim` 1.0.0, `universal-dynamic-bvh3d-nim` 1.1.0, `universal-static-bvh3d-nim` 1.0.0.
- Search of the library for `specular|scatter|henyey|eddington` found **no** specular/scattering/anisotropic-radiation widget.
- Proposed upgrades (no Cartograph production deployment, release or merge in this slot):
  1. `universal-view-factor3d-nim` (`1.1.0 -> 1.2.0`, shared with Part A): per-patch `rhoS`/`rhoD`, deterministic specular chain tracer on `raycastNoAlloc`, incidence-weighted $F^s$, participating-media chain with absorbed/out-scattered split, perfect-mirror column masking.
  2. `universal-rheology3d-nim` (`1.10.0 -> 1.11.0`, shared with Part A): `transportBeta`, `deltaEddingtonScale`, transport $k_{\mathrm{rad}}$, symmetric specular-diffuse total-exchange assembly.
  3. `universal-fluid-coupling3d-nim` (`1.12.0 -> 1.13.0`): aggregate specular-diffuse + transport-P1 band edges into the single conductance + defect per thermal edge.
  4. `universal-pbf-fluid3d-nim` (`1.12.0`): no API change expected; only per-zone scattering coefficients $\sigma_s, g$ supplied through existing zone data — confirm in pre-flight.

---

## 8. Proposed Slice 30 Part B Test Gates

- **SPEC-1 (Reduction & image benchmark):** $\rho_s = 0$ reproduces diffuse view factors; mirror-side box matches attenuated image method within QMC tolerance (`< 5e-4` at 65,536 rays).
- **SPEC-2 (Reciprocity & weighted closure):** incidence-weighted $A_iF^s_{ij}=A_jF^s_{ji}$ within QMC noise; $\max_i|\sum_j(1-\rho_{s,j})F^s_{ij}+\sum_m\alpha_{im}-1| < 10^{-12}$; terminating convention flagged/rejected.
- **SPEC-3 (Truncation & perfect mirrors):** weight-cutoff extension gives zero closure loss; perfect-mirror columns excluded; no phantom absorption on mirrors.
- **SPEC-4 (Specular-diffuse total exchange):** symmetric $W$ (`0` asymmetry), direct radiosity net power equals pairwise sum, isothermal balance with $A_{\mathrm{self}}$.
- **SPEC-5 (Participating chains):** gas + surface + scattered closure `< 1e-13`; pure scattering deposits zero gas energy.
- **SCAT-1 (Delta-Eddington identity):** `< 1e-15`.
- **SCAT-2 (Transport P1 slab):** FV vs closed form `< 1e-5`; $g\to1$ transparent limit; pure-scattering adiabatic gas $|q(0)-q(L)| = 0$.
- **SCAT-3 (DDA split):** $T + \text{abs} + \text{scat} = 1$ to `< 1e-14`; only $\kappa_a$ heats gas.
- **SCAT-4 (Coupled SPD PCG):** First-Law residual `< 1e-12` (f64), exact `0.0` isothermal, SPD every iterate, `(0, 0)` steady-state allocations, bitwise ARC/ORC × SSE2/AVX2 hashes.
