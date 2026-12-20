# Note 101 — Surface-to-Surface Gray-Body Radiative Enclosure Exchange inside Monolithic Thermal PCG (Cycle 100, Slot 0)

**Date:** 2026-12-20
**Cycle / Slot:** Cycle 100 (Slot 0 — Build Slice 26 Research Part A)
**Prototype:** `vault/prototypes/cycle100_graybody_radiation_proto.nim`
**Goal:** Extend `nim-physics`'s ambient-only Stefan–Boltzmann free-surface radiation (`rheology.nim`, `pbf_solver.nim`, `multiphysics_world.nim`) to **exact, multi-reflection, surface-to-surface gray-body radiative exchange** coupled monolithically inside `applyCoupledThermalImplicitPcg` with strict First-Law conservation, Second-Law passivity, SPD M-matrix structure, zero steady-state allocations, and `float32`/`float64` parity.

---

## 1. Literature & Exact Symmetrized Gebhart–Oppenheim Formulation

Consider $N$ diffuse, gray surfaces with areas $A_i > 0$, emissivities $\varepsilon_i \in [0, 1]$, reflectivities $r_i = 1 - \varepsilon_i$, temperatures $T_i > 0$, and view factors $F_{ij} \ge 0$ satisfying reciprocity $S_{ij} = A_i F_{ij} = A_j F_{ji} = S_{ji}$ and enclosure closure $\sum_{j=1}^N F_{ij} + F_{ia} = 1$ (where $F_{ia} \ge 0$ is the view factor to an open blackbody ambient enclosure at $T_a$; $F_{ia} = 0$ for a closed cavity) [Gebhart 1961; Howell, Mengüç, Daun & Siegel 2021; Modest & Mazumder 2021].

Standard radiosity elimination divides by $1 - \varepsilon_i$, which is singular at the blackbody limit $\varepsilon_i = 1$ and yields an asymmetric linear system when $\varepsilon_i \ne \varepsilon_j$. Instead, define $\mathbf{A} = \operatorname{diag}(A_i)$, $\mathbf{E} = \operatorname{diag}(\varepsilon_i)$, $\mathbf{R} = \mathbf{I} - \mathbf{E} = \operatorname{diag}(1 - \varepsilon_i)$, and the symmetric area-view matrix $\mathbf{S} = \mathbf{A}\mathbf{F} = \mathbf{S}^T$. Expanding the Gebhart absorption matrix $\mathbf{W} = \mathbf{A}\mathbf{E}(\mathbf{I} - \mathbf{F}\mathbf{R})^{-1}\mathbf{F}\mathbf{E}$ in its convergent Neumann series and symmetrizing via $\mathbf{R}^{1/2}$ yields:

$$\mathbf{M} = \mathbf{A} - \mathbf{R}^{1/2}\mathbf{S}\mathbf{R}^{1/2}, \qquad \mathbf{W} = \mathbf{E}\Big(\mathbf{S} + \mathbf{S}\mathbf{R}^{1/2}\mathbf{M}^{-1}\mathbf{R}^{1/2}\mathbf{S}\Big)\mathbf{E}$$

and the exact ambient exchange vector $\mathbf{w}_a$ (avoiding catastrophic cancellation when $s_{a,i} = A_i - \sum_j S_{ij} \ll A_i$):

$$\mathbf{w}_a = \mathbf{E}\Big(\mathbf{s}_a + \mathbf{S}\mathbf{R}^{1/2}\mathbf{M}^{-1}\mathbf{R}^{1/2}\mathbf{s}_a\Big).$$

### Mathematical Guarantees
1. **Strict SPD M-Matrix $\mathbf{M}$:** For any $\mathbf{x} \ne \mathbf{0}$, AM–GM plus $\sum_j S_{ij} \le A_i$ gives $\mathbf{x}^T\mathbf{M}\mathbf{x} \ge \sum_i A_i \varepsilon_i x_i^2 > 0$ whenever any surface or ambient in each connected component has $\varepsilon > 0$. Thus $\mathbf{M}$ admits unpivoted dense Cholesky $\mathbf{M} = \mathbf{L}\mathbf{L}^T$ (promoted to `float64` internally for conditioning at $\varepsilon \sim 10^{-4}$).
2. **Singularity-Free at Both Extremes ($\varepsilon = 1$ and $\varepsilon = 0$):**
   - Blackbody ($\varepsilon_i = 1 \implies r_i^{1/2} = 0$): $\mathbf{W} = \mathbf{S} = \mathbf{A}\mathbf{F}$ directly with zero division by $1 - \varepsilon_i$.
   - Perfect mirror / reradiating refractory wall ($\varepsilon_i = 0$): row/column $i$ of $\mathbf{W}$ vanishes identically while its multi-reflection bounce contribution $\mathbf{S}\mathbf{R}^{1/2}\mathbf{M}^{-1}\mathbf{R}^{1/2}\mathbf{S}$ is automatically folded into the effective pairwise exchange $W_{jk}$ between all other surfaces.
3. **Exact Pairwise Graph Laplacian in $\sigma T^4$:**
   $$Q_i^{\text{out}} = \sum_{j \ne i} W_{ij}\,\sigma(T_i^4 - T_j^4) + w_{a,i}\,\sigma(T_i^4 - T_a^4), \qquad W_{ij} = W_{ji} \ge 0, \quad w_{a,i} \ge 0.$$
   - **First Law (Closed Enclosure, $w_a = 0$):** $\sum_i Q_i^{\text{out}} \equiv 0$ identically for all temperatures and emissivities.
   - **Second Law (Passivity):** $\dot{S}_{\text{gen}} = \sum_{i<j} W_{ij}\sigma(T_i^4 - T_j^4)(T_j^{-1} - T_i^{-1}) + \sum_i w_{a,i}\sigma(T_i^4 - T_a^4)(T_a^{-1} - T_i^{-1}) \ge 0$.

---

## 2. Analytical 3D View Factors & Symmetric Sinkhorn–Knopp Projection

- **Analytical Benchmarks (Howell Catalog):** Implemented exact closed-form 3D view factors for coaxial parallel disks (`C-41`, `viewFactorCoaxialDisks`), aligned parallel rectangles (`C-11`, `viewFactorParallelRectangles`), and perpendicular edge-sharing rectangles (`C-14`, `viewFactorPerpRectangles`).
- **Reciprocity & Closure Projection (Sinkhorn & Knopp 1967; Larsen & Howell 1986; Knight 2008):** Numerical/ray-cast view factors $\tilde{F}_{ij}$ violate reciprocity and closure. Symmetrizing $S_{ij} = \tfrac{1}{2}(A_i\tilde{F}_{ij} + A_j\tilde{F}_{ji}) \ge 0$ and applying symmetric geometric Sinkhorn–Knopp scaling $\mathbf{S} \leftarrow \mathbf{D}\mathbf{S}\mathbf{D}$ with $D_i = \sqrt{A_i / \sum_j S_{ij}}$ (all rows for closed cavities; only overflowing rows $\sum_j S_{ij} > A_i$ for open enclosures) restores reciprocity and closure to machine precision while **preserving exact zeros** (occluded pairs remain strictly zero).

---

## 3. Four Numerical Traps Caught & Solved in Monolithic SPD Thermal PCG

Embedding pairwise $W_{ij}\sigma(T_i^4 - T_j^4)$ into `applyCoupledThermalImplicitPcg` (SPD PCG) exposed four concrete numerical traps verified in `vault/prototypes/cycle100_graybody_radiation_proto.nim`:

1. **Trap 1 — Exact Newton Jacobian is Non-Symmetric, while Secant & Mean-Tangent Picard Diverge under Stiff Asymmetric Radiation:**
   - The exact Newton Jacobian has $J_{ij} = -4\sigma W_{ij} T_j^3 \ne -4\sigma W_{ji} T_i^3 = J_{ji}$ (up to $296\times$ asymmetry at $2000\text{ K}$ vs $300\text{ K}$), breaking SPD PCG.
   - The naive symmetric secant conductance $G_{ij}^{\text{sec}} = \sigma W_{ij}(T_i+T_j)(T_i^2+T_j^2)$ underestimates the hot-side derivative $4\sigma W_{ij} T_1^3$ by $4\times$ when $T_1 \gg T_2$ (amplification factor $1 - 4 = -3$). On a stiff hot-foil shock ($C_1=1\text{ J/K}$ @ $2500\text{ K}$ vs $C_2=10^5\text{ J/K}$ @ $300\text{ K}$, $\Delta t = 0.05\text{ s}$), `rlmSecant` **diverges/stalls at `relR = 5.54e-01` (`1809.858 K` vs true `912.253 K`, 98.4% error)** in both `f64` and `f32`, and `rlmMeanTangent` stalls at 80 iterations in `f64`.
   - **Cure — Symmetric Max-Tangent Majorant:**
     $$G_{ij}^{\text{max}}(T_i^*, T_j^*) = 4\sigma W_{ij}\max(T_i^*, T_j^*)^3 = G_{ji}^{\text{max}} \ge 0$$
     (with exact symmetric Newton diagonal $4\sigma W_{ij} (T_i^*)^3$ for isothermal Dirichlet neighbors and ambient $w_{a,i}$). This operator is a **strictly diagonally dominant SPD M-matrix**, **unconditionally contractive** for all $\Delta t > 0$ and all $T_i > 0$, converges in **7–19 iterations** across every stiff shock tested, and preserves **exact First-Law energy conservation $\sum_i C_i(T_i^{(k)} - T_i^0) = 0$ on every single Picard iteration** (even if terminated early). Global conservative positivity scaling $\alpha \in (0, 1]$ on $\Delta\mathbf{T}$ keeps $T_i > 0$ strictly without breaking conservation.
2. **Trap 2 — Catastrophic Cancellation in Naive `T_i^4 - T_j^4`:**
   - Evaluating `(ti*ti)*(ti*ti) - (tj*tj)*(tj*tj)` at $T_1 = 1000.001\text{ K}, T_2 = 1000.0\text{ K}$ in `float32` produces **`1.015e-02` (1.015% error)**.
   - **Cure:** Factored form `diffT4Factored(ti, tj) = (ti - tj) * (ti + tj) * (ti*ti + tj*tj)` cuts the `float32` error by **$1.42\times 10^6\times$** to **`7.155e-09`** (`0.000e+00` in `f64`) and guarantees exact bitwise antisymmetry.
3. **Trap 3 — Multi-Scale Global Residual Blindness:**
   - Normalizing residual by $\max_i(C_i T_i)$ failed on a radiation shield ($C_3 = 10$ between $C_{1,2} = 10^{12}$ walls), terminating early at `4.285%` error in `f32`.
   - **Cure:** Represent isothermal walls as exact Dirichlet nodes ($C \le 0$, matching `applyCoupledThermalImplicitPcg`) and evaluate per-node normalized residuals.
4. **Trap 4 — Stiff $\Delta t$ Floating-Point Residual Amplification in `float32`:**
   - Normalizing $|r_i|$ by $C_i T_i$ caused 1-ULP `float32` rounding at $\Delta t = 10^6\text{ s}$ to appear as $|r_i|/(C_i T_i) \approx 0.33$, preventing convergence detection even at 1-ULP accuracy.
   - **Cure:** Normalize per-node residual by the linearized diagonal $D_{ii} = C_i + \Delta t\sum_j G_{ij}$: $\max_i |r_i| / (D_{ii}\max(T_i^*, T_i^0, 1)) \le \text{tol}$, which is $\Delta t$-invariant across $\Delta t \in [10^{-6}, 10^6]\text{ s}$.

---

## 4. Empirical Verification Results (`vault/prototypes/cycle100_graybody_radiation_proto.nim`)

Measured live under `nim c -r -d:release --mm:arc`:

| Benchmark / Stress Case | `float64` Measured | `float32` Measured |
|---|---|---|
| **T1a:** Infinite Parallel Plates ($\varepsilon \in [0.01, 1.0]$ incl. blackbody) | `maxRelErr = 1.513e-15` | `maxRelErr = 7.854e-08` |
| **T1b:** Concentric Spheres ($r_1=0.25, r_2=1.0$) | `maxRelErr = 3.744e-15` | `maxRelErr = 3.795e-07` |
| **T1c:** Perfect Mirror ($\varepsilon_3=0$) in 3-surface cavity | `W12 relErr = 0.000e+00`, `max|W3*| = 0` | `W12 relErr = 2.980e-08`, `max|W3*| = 0` |
| **T1d:** 6-Face Cube ($\varepsilon \in [10^{-4}, 1.0]$) | `sym = 0.000e+00`, `clos = 4.441e-16` | `sym = 0.000e+00`, `clos = 4.230e-08` |
| **T2:** Coaxial Disks Reciprocity + Sinkhorn–Knopp (4-face noisy, 1 occluded) | `recipErr = 0`, `clos = 9.104e-15`, zero preserved | `recipErr = 0`, `clos = 2.980e-08`, zero preserved |
| **TA:** Stiff Hot Foil ($C=1, 2500\text{ K}$) vs Cold Wall ($C=10^5, 300\text{ K}$), $\Delta t=0.05\text{ s}$ | `Secant`: FAIL (`5.54e-01`); `Mean`: FAIL (80 it); **`MaxTangent`: 9 it (`relR=1.36e-15`, `dE=0`)** | `Secant`: FAIL (`5.54e-01`); `Mean`: 32 it; **`MaxTangent`: 7 it (`relR=5.64e-06`, `dE=2.73e-08`)** |
| **TB:** Exact Dirichlet 3-Plate Radiation Shield ($1000\text{ K} / 400\text{ K}, \Delta t = 10^6\text{ s}$) | `T3=846.227186 K` (`relErr=7.044e-08`, 13 it) | `T3=846.230347 K` (`relErr=3.664e-06`, 11 it) |
| **TC:** Cancellation ($1000.001^4 - 1000^4$) | `naive=2.265e-11`, **`factored=0.000e+00`** | `naive=1.015e-02`, **`factored=7.155e-09`** |
| **TD:** 6-Face Closed Cube (Conduction + Gray Radiation, $\Delta t = 10\text{ s}$) | 19 it, `dE=1.24e-16`, `maxIterDE=4.98e-16`, `Sgen=42.52 > 0` | 10 it, `dE=0.00e+00`, `maxIterDE=6.78e-08`, `Sgen=42.52 > 0` |

---

## 5. Architecture & Cartograph Plan for Build Slice 26

- **Cartograph Audit:** Searched `.cartograph/departments/` (only `woodworking`; no physics department) and `.cartograph/library/` via `rg -L -i "radiat|view.factor|emissiv|thermal|blackbody|gebhart|radiosity|enclosure"`. No standalone radiative view-factor or gray-body enclosure widget exists; existing thermal/rheology logic lives in `universal-rheology3d-nim` (v1.6.0), `universal-pbf-fluid3d-nim` (v1.10.0), and `universal-fluid-coupling3d-nim` (v1.8.0).
- **Planned Reuse & Extraction (Build Slice 26):**
  1. **`src/nim_physics/fluid/rheology.nim` -> `universal-rheology3d-nim` (`v1.6.0 -> v1.7.0`):** Add `diffT4Factored`, analytical 3D view factors (`viewFactorCoaxialDisks`, `viewFactorParallelRectangles`, `viewFactorPerpRectangles`), `projectSymmetricViewFactors` (Sinkhorn–Knopp), and `buildGrayBodyExchangeMatrix` (float64-promoted SPD Cholesky Gebhart–Oppenheim exchange matrix $\mathbf{W}, \mathbf{w}_a$).
  2. **`src/nim_physics/fluid/multiphysics_world.nim` -> `universal-fluid-coupling3d-nim` (`v1.8.0 -> v1.9.0`):** Add `SolidRadiativeEdge[T]` (`kindA/ownA/subA`, `kindB/ownB/subB`, `wRad`) + per-solid ambient radiative exchange `radAmbientArea` / `emissivity` on `SolidThermalState[T]`, and fold the symmetric Max-Tangent Majorant + `diffT4Factored` + $D_{ii}$-normalized Picard residual directly into `applyCoupledThermalImplicitPcg` (zero steady-state allocs, dry & wet modes, bitwise-identical `REG-1` when disabled).
- **References:**
  - Gebhart, B. (1961), *"Surface temperature calculations in radiant surroundings of arbitrary complexity—for gray, diffuse radiation"*, *Int. J. Heat Mass Transfer*, 3(4), 341–346.
  - Howell, J. R., Mengüç, M. P., Daun, K., & Siegel, R. (2021), *Thermal Radiation Heat Transfer* (7th ed., CRC Press); *Catalog of Radiation Heat Transfer Configuration Factors* (`thermalradiation.net`).
  - Modest, M. F., & Mazumder, S. (2021), *Radiative Heat Transfer* (4th ed., Academic Press).
  - Sinkhorn, R., & Knopp, P. (1967), *Pacific J. Math.*, 21(2), 343–348; Knight, P. A. (2008), *SIAM J. Matrix Anal. Appl.*, 30(1), 261–275.
  - Larsen, M. E., & Howell, J. R. (1986), *ASME J. Heat Transfer*, 108(1), 239–242.
