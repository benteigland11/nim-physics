# 085 — Multi-Phase Thermal Conduction, Multi-Species Phase Change & Liquid–Liquid Interfacial Marangoni (Cycle 84, Slot 0)

**Date:** 2026-12-19  
**Cycle / Slot:** Cycle 84 (Slot 0 — Build Slice 22 Research)  
**Focus:** Extending `nim-physics`'s single-phase thermal + free-surface Marangoni stack (Slices 20–21) to coupled multi-phase systems with sharp conductivity/density/heat-capacity/latent-heat jumps and liquid–liquid interfacial tension + thermocapillary Marangoni stress ($\sigma_{\alpha\beta}(T)$), including multi-phase ($P \ge 3$) triple junctions.

---

## 1. Architectural Gap Audit (Live Codebase Inspection)

Inspecting `src/nim_physics/fluid/{rheology,pbf_solver}.nim` after Build Slice 21 revealed three concrete findings:

1. **Multi-phase thermal conduction & latent heat are already structurally wired, but unverified across sharp property jumps:**
   - `FluidPhaseDef[T]` already carries per-phase `thermal`, `thermalVisc`, `buoyancy`, `marangoni`, and `thermalSurfaceBc`.
   - `applyThermalImplicitPcg` uses pairwise-symmetric conductance $G_{ij} = V_i V_j \frac{4 k_i k_j}{k_i + k_j} \frac{-W'_{ij}/r_{ij} \cdot r_{ij}^2}{r_{ij}^2 + \varepsilon^2}$ with per-phase $m_i, c_{\text{eff},i}, k_i$, where multiphase `f.scratch.rho[i] = phi_i * rho_{0,\alpha}` ensures $V_i = m_i / \rho_i = V_{0,i} / \phi_i$ is phase-density-independent.
   - However, no benchmark or invariant gate yet verifies discontinuous conductivity jumps ($k_1/k_0 = 10$), multi-species density/heat-capacity ratios ($\rho_1/\rho_0 = 5$, $c_{p,0}/c_{p,1} = 8$), or mixed latent-heat phase change ($L_0 > 0, L_1 = 0$).

2. **Liquid–liquid interfacial tension & Marangoni ($\sigma_{\alpha\beta}(T)$) are completely absent:**
   - `surfGrad1Worker` computes the total fluid unity gradient $\nabla 1_i = \sum_j V_j \nabla W_{ij}$ summing over *all* fluid phases. At an internal liquid–liquid interface (e.g., an oil droplet immersed in water, or a 3-phase triple junction), $\nabla 1_i \approx \mathbf{0}$, so free-surface `MarangoniDef` produces **zero** interfacial force.
   - Free-surface `MarangoniDef` also applies only the perturbation $\Delta\sigma(T) = \sigma_T(T - T_{\text{ref}})$ with the single-sided factor of $2$ ($\delta_i = 2|\nabla 1_i|/\Xi_1$) because vacuum has no particles. At a liquid–liquid interface, **both** phases have particles, so each side integrates to $0.5$ and their sum is already $1.0$ (**no factor of 2**).

3. **Latent multiphase bug discovered in Slice 21 `marangoniFluidForceWorker`:**
   - `pbf_solver.nim:3432` currently computes mass-weighted CSS divergence:
     $$\mathbf{a}_i = \sum_j m_j \left(\frac{\mathbf{\Pi}_i}{\rho_i^2} + \frac{\mathbf{\Pi}_j}{\rho_j^2}\right) \nabla_i W_{ij} \implies \mathbf{F}_{ij} = \left(\frac{m_j}{m_i} V_i^2 \mathbf{\Pi}_i + \frac{m_i}{m_j} V_j^2 \mathbf{\Pi}_j\right) \nabla_i W_{ij}$$
   - For single-phase ($m_i = m_j$), this is exact. At a **10:1 density ratio** ($m_j/m_i = 10$), it preserves $\mathbf{F}_{ij} = -\mathbf{F}_{ji}$ but **corrupts the stress divergence by $m_j/m_i$**, causing **64.6%–72.7% Laplace pressure error** (empirically verified in §3.3 below).
   - Switching to **Hu & Adams (2006) Eq. (19) Volume-Weighted Conservative CSS**:
     $$\mathbf{F}_{ij} = \left(V_i^2 \mathbf{\Pi}_i + V_j^2 \mathbf{\Pi}_j\right) \nabla_i W_{ij}, \qquad \mathbf{a}_i = \frac{1}{m_i} \sum_j \left(V_i^2 \mathbf{\Pi}_i + V_j^2 \mathbf{\Pi}_j\right) \nabla_i W_{ij}$$
     is 100% identical for single-phase, strictly pairwise-antisymmetric ($\sum_i \mathbf{F}_i = \mathbf{0}$), and **100% invariant to density ratio**.

---

## 2. Mathematical Formulation & Literature Synthesis

### 2.1 Multi-Phase Discontinuous-Conductivity Thermal Conduction (Cleary & Monaghan 1999)
For $P$ fluid phases with distinct $(\rho_{0,\alpha}, c_{p,\alpha}, k_\alpha, L_\alpha, T_{\text{sol},\alpha}, T_{\text{liq},\alpha})$, the harmonic-mean conductance
$$G_{ij} = V_i V_j \frac{4 k_i k_j}{k_i + k_j} \frac{-W'_{ij}/r_{ij} \cdot r_{ij}^2}{r_{ij}^2 + 0.01 H^2}$$
is strictly symmetric ($G_{ij} = G_{ji} \ge 0$), ensuring:
- **Exact flux continuity** across a discontinuous $k_1/k_0$ interface ($k_0 \partial_n T_0 = k_1 \partial_n T_1$),
- **Strictly SPD** linear operator $\mathbf{A} = \operatorname{diag}(m_i c_{\text{eff},i}) + \Delta t\,\mathbf{L}_G$ for arbitrary $c_{p,\alpha}/c_{p,\beta}$ and $\rho_\alpha/\rho_\beta$,
- **Exact global enthalpy conservation** $\sum_i m_i H_i^{n+1} = \sum_i m_i H_i^n$ even when only a subset of phases undergo latent-heat phase change ($L_0 > 0, L_1 = 0$).

### 2.2 Multi-Phase Interfacial Conservative CSS Tensor (Lafaurie 1994; Hu & Adams 2006; Adami et al. 2010)
Given a $P \times P$ symmetric interfacial tension table (analogous to `cohesionMatrix` in `PbfFluidSystem[T]`) with zero diagonal ($\alpha = \beta$ reserved for free-surface `MarangoniDef`):
$$\sigma_{\alpha\beta}(T) = \max\!\Big(0,\; \sigma_{0,\alpha\beta} + \sigma_{T,\alpha\beta}\,(T - T_{\text{ref},\alpha\beta})\Big), \qquad \sigma_{\alpha\beta} = \sigma_{\beta\alpha},\quad \sigma_{\alpha\alpha} = 0$$
For particle $i \in \alpha$, accumulate the volume-weighted color gradient toward each foreign phase $\beta \neq \alpha$:
$$\mathbf{g}_i^{(\alpha\beta)} = \sum_{j \in \beta} V_j \nabla_i W(\mathbf{r}_i - \mathbf{r}_j, H)$$
Because $\int_{\alpha} |\mathbf{g}^{(\alpha\beta)}|\,dn \approx 0.5$ and $\int_{\beta} |\mathbf{g}^{(\beta\alpha)}|\,dn \approx 0.5$, their sum across both sides of the $\alpha$–$\beta$ interface equals $1.0$ (**no factor of 2**). The multi-phase interfacial Capillary Stress Tensor at particle $i \in \alpha$ is:
$$\mathbf{\Pi}_i^{\text{int}} = \sum_{\beta \neq \alpha,\; |\mathbf{g}_i^{(\alpha\beta)}| H \ge g_{\min}} \sigma_{\alpha\beta}(T_i)\,\frac{|\mathbf{g}_i^{(\alpha\beta)}|}{\Xi_1}\,\left(\mathbf{I} - \hat{\mathbf{n}}_i^{(\alpha\beta)} \otimes \hat{\mathbf{n}}_i^{(\alpha\beta)}\right), \qquad \hat{\mathbf{n}}_i^{(\alpha\beta)} = \frac{\mathbf{g}_i^{(\alpha\beta)}}{|\mathbf{g}_i^{(\alpha\beta)}|}$$
And the conservative volume-weighted force is:
$$\mathbf{F}_i^{\text{int}} = \sum_j \left(V_i^2 \mathbf{\Pi}_i^{\text{int}} + V_j^2 \mathbf{\Pi}_j^{\text{int}}\right) \nabla_i W_{ij}$$
By the divergence theorem on a closed curved interface with outward normal $\hat{\mathbf{n}}$ and mean curvature $\kappa = -\nabla \cdot \hat{\mathbf{n}}$:
$$\nabla \cdot \mathbf{\Pi}^{\text{int}} = \Big(\nabla_s \sigma_{\alpha\beta}(T) + \sigma_{\alpha\beta}(T)\,\kappa\,\hat{\mathbf{n}}\Big)\,\delta_s$$
- **Normal term ($\sigma \kappa \hat{\mathbf{n}}$):** produces inward Laplace compression $\Delta p = 2\sigma_{\alpha\beta}/R$ on a 3D droplet of radius $R$ (integrated radial force $-8\pi R\sigma_{\alpha\beta}$).
- **Tangential term ($\nabla_s \sigma_{\alpha\beta}(T)$):** for $\sigma_T < 0$ in a linear gradient $T(x) = T_0 + G x$, produces surface traction toward the cold pole ($-x$) with analytical integral $\int_S f_{s,x}\,dA = \frac{8}{3}\pi R^2 \sigma_T G$, driving viscous thermocapillary migration toward the hot pole ($+x$) at the **Young–Goldstein–Block (1959)** analytical speed:
  $$U_{\text{YGB}} = \frac{-2\,\sigma_T\,R\,G}{(2\mu_o + 3\mu_i)(2 + k_i/k_o)}$$
- **Multi-phase ($P \ge 3$) triple junctions:** summing over all foreign phases $\beta \neq \alpha$ naturally handles arbitrary asymmetric $(\sigma_{01}, \sigma_{12}, \sigma_{20})$ with exact pairwise momentum conservation.

### 2.3 Why Volume-Weighted Hu & Adams (2006) Beats Both Mass-Weighted and Density-Weighted Conservative CSS
We tested an Adami-inspired density-weighted CSS variant ($w_{\alpha\beta} = \frac{2\rho_{0,\alpha}}{\rho_{0,\alpha} + \rho_{0,\beta}}$, satisfying $\frac{1}{2}(w_{\alpha\beta} + w_{\beta\alpha}) = 1$ and bridging liquid–liquid $w=1$ to free-surface $w=2$ as $\rho_\beta \to 0$). Empirically (§3.3), because $\mathbf{F}_{ij} = (V_i^2 \mathbf{\Pi}_i + V_j^2 \mathbf{\Pi}_j)\nabla_i W_{ij}$ is strictly pairwise antisymmetric, the light particle $i$ still receives the equal-and-opposite $V_j^2 \mathbf{\Pi}_j \nabla_i W_{ij}$ force from its heavy neighbor $j$, so density-weighting does **not** reduce light-phase acceleration (`0.009` vs `0.008 m/s^2`) while slightly increasing Laplace error (`9.41%` vs `9.24%`). Therefore, **pure volume-weighted Hu & Adams (2006) CSS ($w_{\alpha\beta} = 1$)** is the cleanest, most accurate conservative formulation for liquid–liquid interfaces, while free-surface (fluid–vacuum) retains the single-sided factor of $2$ in `evalMarangoniStressTensor`.

---

## 3. Empirical Nim 2.4.4 Verification (`-d:release --mm:arc -ffp-contract=off`)

Prototypes executed:
- `vault/prototypes/cycle84_multiphase_thermal_marangoni_proto.nim`
- `vault/prototypes/cycle84_css_density_convergence.nim`

### 3.1 Test 1 — Multi-Phase Composite Slab ($10:1$ $k$, $5:1$ $\rho$, $8:1$ $c_p$, Mixed Latent Heat)
24×5×5 periodic-in-$y,z$ composite slab ($x < 0.5$: $k_0 = 1, \rho_0 = 1000, c_{p,0} = 4000$; $x \ge 0.5$: $k_1 = 10, \rho_1 = 5000, c_{p,1} = 500$; Dirichlet walls $T_L = 300\text{ K}, T_R = 400\text{ K}$, exact $T_{\text{int}} = 390.9091\text{ K}$):

| Precision | PCG Iters | Steady-State $L_2$ Err | Max $|\Delta T|$ Err | Isolated Mixed-Latent $|\Delta H|/H$ |
|---|---:|---:|---:|---:|
| `float64` | 54 | `1.937e-02` (1.94%) | `3.487 K` | `0.000e+00` |
| `float32` | 99 | `1.937e-02` (1.94%) | `3.487 K` | `0.000e+00` |

### 3.2 Test 2 & Test 4 — Planar 2-Phase Interface ($1:1$ & $10:1$) & 3-Phase Triple Junction
| Benchmark | Precision | $\rho_1/\rho_0$ | Area Err ($\Xi_1=1$) | Side0 / Side1 Split | $|\sum \mathbf{F}_i|$ |
|---|---|---:|---:|---:|---:|
| Planar 2-Phase Marangoni | `float64` | 1.0 | 5.55% | 0.4722 / 0.4722 | `2.821e-18 N` |
| Planar 2-Phase Marangoni | `float64` | 10.0 | 5.55% | 0.4722 / 0.4722 | `2.821e-18 N` |
| Planar 2-Phase Marangoni | `float32` | 10.0 | 5.55% | 0.4722 / 0.4722 | `7.537e-10 N` |
| 3-Phase Triple Junction ($\sigma=0.04/0.05/0.06$) | `float64` | 1.0 | — | — | `1.774e-18 N` |
| 3-Phase Triple Junction ($\sigma=0.04/0.05/0.06$) | `float32` | 1.0 | — | — | `3.847e-09 N` |

*(Note: `side0 = side1 = 0.4722` confirms both the exact 0.5/0.5 two-sided split — no factor of 2 — and the lattice quadrature factor $\Xi_1 \approx 0.9445$ for Wendland C2 at $H = 2.1\Delta x$.)*

### 3.3 Test 3 — 3D Spherical Droplet: Mass-Weighted vs Volume-Weighted vs Density-Weighted CSS
Sphere $R = 0.18\text{ m}$ in periodic cube $L = 0.70\text{ m}$, $\sigma_0 = 0.05\text{ N/m}$, exact radial force $-8\pi R\sigma_0 = -0.22619\text{ N}$; Marangoni $G = 100\text{ K/m}, \sigma_T = -0.001\text{ N/(m}\cdot\text{K)}$, exact tangential integral $\frac{8}{3}\pi R^2 \sigma_T G = -2.7143\times 10^{-2}\text{ N}$:

| Config | $\rho_1/\rho_0$ | Mass-Weighted Laplace Err | **Vol-Weighted (Hu & Adams)** Laplace Err | Density-Weighted Laplace Err | $|\sum \mathbf{F}|$ |
|---|---:|---:|---:|---:|---:|
| `f64` $14^3$ ($R/\Delta x=3.6$) | 1.0 | 11.50% | **11.50%** | 11.50% | `1.000e-17 N` |
| `f64` $21^3$ ($R/\Delta x=5.4$) | 1.0 | 9.24% | **9.24%** | 9.24% | `5.076e-17 N` |
| `f64` $28^3$ ($R/\Delta x=7.2$) | 1.0 | 9.90% | **9.90%** | 9.90% | `1.268e-16 N` |
| `f64` $14^3$ ($R/\Delta x=3.6$) | **10.0** | **64.61% (BROKEN)** | **11.50% (INVARIANT)** | 12.55% | `5.407e-17 N` |
| `f64` $21^3$ ($R/\Delta x=5.4$) | **10.0** | **72.67% (BROKEN)** | **9.24% (INVARIANT)** | 9.41% | `7.594e-17 N` |
| `f32` $14^3$ ($R/\Delta x=3.6$) | **10.0** | **64.61% (BROKEN)** | **11.50% (INVARIANT)** | 12.55% | `1.424e-08 N` |

3D droplet Marangoni tangential integral at $R/\Delta x = 3.6$: `-2.342e-02 N` vs exact `-2.714e-02 N` (`13.70%` raw error with $\Xi_1=1$, exact cold-pole $-x$ pumping sign, $|\sum \mathbf{F}| = 1.075\times 10^{-17}\text{ N}$ `f64` / `9.798e-09 N` `f32`; droplet area integral error `0.41%`).

---

## 4. Cartograph Audit & Widget Plan

- Verified `.cartograph/departments/` (only `woodworking`; no physics department) and searched `.cartograph/library/` `widget.json` files for `thermal|marangoni|multiphase|surface|tension|cfl|darcy|porous|fluid|rheology`.
- Existing validated Nim widgets to reuse and upgrade in **Build Slice 22** (no duplicate new widget needed):
  1. `universal-rheology3d-nim` (`v1.2.0 -> v1.3.0`): Add `InterfacialTensionPairDef[T]` (per-pair $\sigma_0, \sigma_T, T_{\text{ref}}$), `evalInterfacialSigma`, and `accumInterfacialCssTensor` (two-sided $\delta = |\mathbf{g}|/\Xi_1$, no factor of 2).
  2. `universal-pbf-fluid3d-nim` (`v1.6.0 -> v1.7.0`): Add `interfacialTensionMatrix: seq[InterfacialTensionPairDef[T]]` ($P\times P$ symmetric pair table), volume-weighted Hu & Adams (2006) CSS divergence $(V_i^2 \mathbf{\Pi}_i + V_j^2 \mathbf{\Pi}_j)\nabla_i W_{ij}$ (fixing the 72.7% multiphase density-ratio bug in `marangoniFluidForceWorker` as well), and multi-phase thermal/interfacial tests.
  3. `universal-fluid-coupling3d-nim` (`v1.4.0`): Audit in Cycle 85/86 if porous/Darcy solid coupling warrants `v1.5.0`.

---

## 5. Draft Build Slice 22 Invariant Gates (Part A — Multi-Phase Thermal & Interfacial Marangoni)

- **MPT-1 (Composite Slab Discontinuous Conductivity):** 10:1 $k$, 5:1 $\rho$, 8:1 $c_p$ composite slab matches analytical piecewise-linear $T(x)$ to $< 2.5\%$ $L_2$ in `f64` & `f32`.
- **MPT-2 (Multi-Species Latent-Heat Conservation):** Isolated 2-phase equilibration ($L_0 > 0, L_1 = 0$) conserves total enthalpy to $\le 10^{-14}$ (`f64`) / $\le 10^{-6}$ (`f32`) with zero discrete maximum principle violation.
- **IM-1 (Density-Ratio-Invariant Interfacial CSS Momentum & Laplace):** 3D droplet at $\rho_1/\rho_0 = 10$ matches $\rho_1/\rho_0 = 1$ radial Laplace force identically (fixing the 72.7% mass-weighted error) with $|\sum \mathbf{F}_i| \le 10^{-14}\text{ N}$ (`f64`) / $\le 10^{-7}\text{ N}$ (`f32`).
- **IM-2 (Interfacial Marangoni Traction & YGB Direction):** 3D droplet in linear $T(x) = T_0 + G x$ ($\sigma_T < 0$) reproduces $\frac{8}{3}\pi R^2 \sigma_T G$ tangential pumping toward the cold pole and migrates toward the hot pole.
- **IM-3 (3-Phase Triple Junction Conservation & Determinism):** Asymmetric 3-phase $(\sigma_{01}, \sigma_{12}, \sigma_{20})$ preserves $|\sum \mathbf{F}_i| \le 10^{-14}\text{ N}$ (`f64`), `0.00 allocs/step`, and bitwise-exact `ser == T1 == T4`.

---

## 6. References

1. P. W. Cleary, J. J. Monaghan, *"Conduction modelling using smoothed particle hydrodynamics,"* *J. Comput. Phys.* **148**(1):227–264 (1999).
2. B. Lafaurie, C. Nardone, R. Scardovelli, S. Zaleski, G. Zanetti, *"Modelling merging and fragmentation in multiphase flows with SURFER,"* *J. Comput. Phys.* **113**(1):134–147 (1994).
3. X. Y. Hu, N. A. Adams, *"A multi-phase SPH method for macroscopic and mesoscopic flows,"* *J. Comput. Phys.* **213**(2):844–861 (2006).
4. S. Adami, X. Y. Hu, N. A. Adams, *"A new surface-tension formulation for multi-phase SPH using a reproducing divergence approximation,"* *J. Comput. Phys.* **229**(5):1909–1926 (2010).
5. N. O. Young, J. S. Goldstein, M. J. Block, *"The motion of bubbles in a vertical temperature gradient,"* *J. Fluid Mech.* **6**(3):350–356 (1959).
6. M. Hopp-Hirschler, M. S. Shadloo, U. Nieken, *"A Smoothed Particle Hydrodynamics approach for thermo-capillary flows,"* *Comput. Fluids* **176**:1–19 (2018).
