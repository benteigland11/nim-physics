# Cycle 93 (Slot 1) — Heterogeneous Dynamic Thermal Boundaries & Conjugate Solid–Solid Contact Conduction

**Date:** 2026-12-20  
**Cycle:** 93 (Slot 1 — Build Slice 24 Research Part B)  
**Prototype:** `vault/prototypes/cycle93_dynamic_thermal_and_contact_proto.nim` (verified in `float64` & `float32`, `-d:release --mm:arc`)

---

## 1. Motivation & Live Codebase Audit

Build Slice 23 (`092-slice23-build-results.md`) added per-sample heterogeneous thermal boundary conditions (`k_b`, `h_b` harmonic Robin–Cleary conductance, `q''_b` imposed wall flux, and directed outward normal $\hat{\mathbf{n}}_b$) to **static** SPH boundaries, and unified static thermal walls into `applyCoupledThermalImplicitPcg`. Auditing `src/nim_physics/fluid/multiphysics_world.nim` reveals two major thermal gaps for **dynamic** solids (`Rigid`, `SoftBody`, `Articulation` links):

1. **Uniform-only dynamic boundary thermal properties:** `SolidThermalState[T]` currently holds only scalar `(enabled, temp, heatCapacity, conductivity)` per body/link. Dynamic walls cannot represent spatially heterogeneous coatings/insulation (e.g., half copper $k_b = 400$, half adiabatic foam $k_b = 0$), thin thermal barrier coatings / interfacial Robin HTC $h_b$, imposed surface heat flux $q''_b$, rotated outward normals $\hat{\mathbf{n}}_b$ for directed area weighting, or internal volumetric heat generation $Q_s$ (W) (Joule heating / battery cells).
2. **Zero direct solid–solid conjugate contact conduction & dry-mode early exit:**
   - Two touching solids (`Rigid–Rigid` in `w.cache.curr`, `Rigid–Soft` in `softRigidScratch`, `Rigid–Art` in `c.raContacts`, `Soft–Art` in `c.saContacts`) currently exchange **zero direct heat** across their mechanical contact manifolds; they can only exchange heat indirectly if interstitial fluid particles happen to sit between them.
   - `applyCoupledThermalImplicitPcg` exits early when `nf == 0` or `not f.hasActiveThermal()`, preventing dry-mode solid–solid conjugate conduction entirely.

---

## 2. Physics & Mathematical Formulation

### 2.1 Heterogeneous Dynamic Thermal Boundaries & Internal Heat Source $Q_s$

Extend each dynamic solid's thermal state with an optional internal volumetric heat source `heatSourceW*: T` ($Q_s$ in W, default `0`), and allow optional per-sample dynamic boundary arrays `(localCond, localRobinH, localFlux, localNormal)` packed into the dynamic boundary SoA (`dbCond`, `dbRobinH`, `dbFlux`, `dbNormal`) only when heterogeneous dynamic thermal properties are active (zero overhead when inactive).

- **Outward normal transformation:** For rigid bodies (`FluidRigidBinding`) and articulation links (`ArtFluidBinding`), local normals rotate live by the body/link world orientation $\hat{\mathbf{n}}_b = R \hat{\mathbf{n}}_{\text{local},k}$. For deformable `SoftFluidBinding`, unit surface normals are computed live from deformed triangle vertices $(\mathbf{p}_1 - \mathbf{p}_0) \times (\mathbf{p}_2 - \mathbf{p}_0)$. When normals are absent, area weighting falls back to isotropic $\Xi_{\text{iso}} = 0.592824$ (exact parity with Slice 23 static walls).
- **Harmonic series Robin–Cleary conductance:** For fluid particle $i$ and dynamic boundary sample $b$ belonging to solid node $s$:
  $$A_{\text{eff},ib} = \Xi_{w,\text{flux}}^{-1}\, V_i V_b \left(-\frac{W'(r_{ib})}{r_{ib}}\right) \max\!\big((\mathbf{x}_i - \mathbf{x}_b)\cdot\hat{\mathbf{n}}_b,\, 0\big), \qquad G_{ib}^{\text{eff}} = \mathrm{evalRobinWallConductance}(k_i, k_b, h_b, A_{\text{eff},ib}, G_{ib}^{\text{base}})$$
  - When $k_b \le 0$ and $h_b \le 0$, $G_{ib}^{\text{eff}} = 0$ (strictly adiabatic patch).
  - When $k_b \le 0$ and $h_b > 0$ (pure Robin HTC on a lumped solid), $G_{ib}^{\text{eff}} = h_b A_{\text{eff},ib}$ — **trap avoided:** `solidThermalLookup` must check `(sK > 0 or sH > 0)`, not merely `sK > 0`.
  - Adding $+\Delta t\, G_{ib}^{\text{eff}}$ symmetrically to $(A_{ii}, A_{ss})$ and $-\Delta t\, G_{ib}^{\text{eff}}$ to $(A_{is}, A_{si})$ preserves strict SPD structure and exact machine-precision energy conservation for arbitrary heterogeneous $(k_b, h_b)$.
- **Energy-consistent heat injection semantics:**
  - **Internal heat source $Q_s$ (W)** on finite-capacity solid ($C_s > 0$): adds $+\Delta t\, Q_s$ to `thermSolidB[sNode]`. Global energy balance is exact: $\Delta E_{\text{th}} = \sum_i m_i \Delta H_i + \sum_s C_s \Delta T_s = \Delta t \sum_s Q_s$.
  - **Imposed surface heat flux $q''_b$ ($\text{W/m}^2$):** adds $+\Delta t\, q''_b A_{\text{eff},ib}$ into fluid particle $i$ (`bAcc`), matching static Neumann walls for isothermal dynamic walls ($C_s \le 0$) and thin-film fluid-facing surface heaters.

### 2.2 Conjugate Solid–Solid Thermal Contact Conduction

For two contacting solids $A$ and $B$ with thermal conductivities $k_A, k_B$, harmonic mean conductivity $k_s = \frac{2 k_A k_B}{k_A + k_B}$, and total normal contact force $F_n = \sum_p J_{n,p} / \Delta t > 0$, we define three physically standard, pure-kernel models in `rheology.nim` (`evalSolidContactConductance[T]`):

1. **Constant pair conductance (`tccConstant`):**
   $$G_c = G_0 \quad [\text{W/K}] \quad (F_n > 0)$$
2. **Cooper–Mikic–Yovanovich (1969) plastic asperity model (`tccCmyPlastic`):**
   $$G_c = 1.25\, k_s \frac{m}{\sigma_r} A_{\text{app}} \left(\frac{F_n}{A_{\text{app}} H_c}\right)^{0.95}$$
   where $\sigma_r = \sqrt{\sigma_A^2 + \sigma_B^2}$ is combined RMS roughness (m), $m = \sqrt{m_A^2 + m_B^2}$ is combined RMS asperity slope, $H_c = \min(H_A, H_B)$ is softer Vickers microhardness (Pa), and $A_{\text{app}}$ is apparent contact area ($\text{m}^2$). Note that $G_c \propto A_{\text{app}}^{0.05} F_n^{0.95}$ is nearly insensitive to $A_{\text{app}}$ (a $100\times$ change in $A_{\text{app}}$ shifts $G_c$ by only $1.26\times$).
3. **Holm (1958) / Batchelor–O'Brien (1977) Hertzian elastic macro-constriction (`tccHertzElastic`):**
   $$a_H = \left(\frac{3 F_n R^*}{4 E^*}\right)^{1/3}, \qquad G_c = 2\, k_s\, a_H$$
   Exact analytical thermal constriction conductance of two half-spaces joined over a circular Hertz spot of radius $a_H$ ($R_c = \frac{1}{4 k_A a_H} + \frac{1}{4 k_B a_H} = \frac{1}{2 k_s a_H}$).

### 2.3 Critical Trap Discovered & Solved: Subadditive Contact-Point Aggregation

Discrete mechanical solvers produce $N_c \ge 1$ contact points per touching solid pair (e.g., $N_c = 4$ for a box–box face manifold, $N_c = 20$ for a soft-body patch). Evaluating $G_c$ per contact point instead of per physical solid pair causes severe tessellation-dependent inflation:
- `tccConstant`: $G_{\text{naive}} / G_{\text{exact}} = N_c$ (**4.00×** at $N_c=4$, **20.00×** at $N_c=20$).
- `tccHertzElastic` ($F_n^{1/3}$ is concave): $G_{\text{naive}} / G_{\text{exact}} = N_c^{2/3}$ (**2.52×** at $N_c=4$, **7.37×** at $N_c=20$).
- `tccCmyPlastic` ($F_n^{0.95}$): $G_{\text{naive}} / G_{\text{exact}} = N_c^{0.05}$ (**1.07×** at $N_c=4$, **1.16×** at $N_c=20$).

**Solution:** Aggregate normal impulses $F_{n,\text{pair}} = \sum_p J_{n,p} / \Delta t$ across all 4 solid–solid contact paths (`Rigid–Rigid`, `Rigid–Soft`, `Rigid–Art`, `Soft–Art`) into a pre-allocated, canonically sorted (`nodeA < nodeB`) edge list `solidThermalEdges: seq[SolidThermalEdge[T]]` FIRST, then evaluate `evalSolidContactConductance` **once per unique physical pair**.
- Eliminates **100%** of manifold-point-count and mesh-tessellation artifacts.
- Preserves **exact SPD structure**, **exact energy conservation**, **zero steady-state heap allocations**, and **bitwise-identical `S == T1 == T4 == T8` matvec ordering**.
- Allows `applyCoupledThermalImplicitPcg` to run seamlessly in **dry mode (`nf == 0`)** as well as **4-domain wet mode (`Fluid + Rigid + Soft + Articulation`)**.

---

## 3. Empirical Verification Results (`cycle93_dynamic_thermal_and_contact_proto.nim`)

| Experiment | Metric | `float64` Result | `float32` Result | Gate |
|---|---|---|---|---|
| **EXP 1: Aggregation Trap** (`Nc = 4, 20`) | Naive/exact inflation (`Const / CMY / Hertz`) | `Nc=4: 4.000 / 1.072 / 2.520`; `Nc=20: 20.00 / 1.162 / 7.368` | Identical (`N_c^{2/3}` exact) | Pair aggregation eliminates 100% |
| **EXP 2a: 2-Body Dry Contact** ($\Delta t/\tau \in [10^{-2}, 10^2]$) | BE $\Delta T$ relErr & `|dE|/E0` (iters) | `0.000e+00 .. 1.395e-12`, `|dE|/E0 <= 2.24e-15` (2 iters) | `0.000e+00 .. 1.740e-05`, `|dE|/E0 <= 2.40e-07` (2–3 iters) | Unconditional stability |
| **EXP 2b: Extreme Stiffness** ($\Delta t/\tau = 10^5$) | BE $\Delta T$ relErr & `|dE|/E0` (iters) | `1.789e-11`, `8.250e-13` (3 iters) | `7.090e-03`, `1.205e-04` (3 iters, $\kappa \sim 1/\varepsilon_{\text{f32}}$) | Stable; `f32` guard $\Delta t/\tau \lesssim 10^3$ |
| **EXP 2c: 10-Body Stiff Chain** ($\Delta t G/C \approx 10^3$) | PCG iters, relResid, `|dE|/E0` | `10 iters`, `3.142e-14`, `0.000e+00` | `14 iters`, `7.874e-07`, `5.047e-07` | Exact conservation |
| **EXP 2d: Dynamic–Isothermal** ($\Delta t = \tau$) | $T_1$ vs exact BE `350.0 K` | `350.000000` (`err = 0.000e+00`, 1 iter) | `350.000000` (`err = 0.000e+00`, 1 iter) | Exact |
| **EXP 3: Scaling Laws** ($100\times F_n$) | Power-law exponent error (`CMY` / `Hertz`) | `1.110e-16` / `0.000e+00` | `7.963e-10` / `1.549e-08` | Machine precision |
| **EXP 4/5: 3D Rotated Het. Wall** (`rotQ = 1.13 rad`) | Interior $A_{\text{eff}}$ vs $\Delta x^2$ & adiabatic $G$ | `0.0001%` err, `0.000e+00` adiabatic | `0.0001%` err, `0.000e+00` adiabatic | Rotationally invariant |
| **EXP 6: 4-Domain Monolithic** (`Qs = 0 / 100 W`) | PCG iters, `|dE - dt*Qs|/E0` | `4 iters`, `3.745e-16` / `0.000e+00` | `3 iters`, `1.005e-07` / `1.005e-07` | Exact 4-domain conservation |

---

## 4. Preliminary Slice 24 API & Cartograph Audit

### 4.1 Additive Opt-In Extensions (100% Backward Compatible with Slice 23)
- **`rheology.nim` (`universal-rheology3d-nim` v1.4.0 → v1.5.0):**
  - `ThermalContactKind* = enum { tccNone, tccConstant, tccCmyPlastic, tccHertzElastic }`
  - `ThermalContactModel*[T: SomeFloat]` + `defaultThermalContactModel[T]()`
  - Pure kernel `evalSolidContactConductance*[T](m, kA, kB, normalForceN): T`
- **`multiphysics_world.nim` (`universal-fluid-coupling3d-nim` v1.6.0 → v1.7.0):**
  - `SolidThermalState[T]`: add `heatSourceW*: T` (default `0`).
  - `MultiPhysicsConfig[T]`: add `enableSolidContactConduction*: bool` (default `false`) and `solidContactThermal*: ThermalContactModel[T]` (default `tccNone`).
  - Per-binding optional heterogeneous dynamic thermal sample setters (`setRigidBoundaryThermalSample`, `setSoftBoundaryThermalSample`, `setArtLinkBoundaryThermalSample`) populating zero-alloc dynamic SoA fields (`dbCond`, `dbRobinH`, `dbFlux`, `dbNormal`) only when active.
  - Pair-aggregated canonical `solidThermalEdges` gathered from `w.cache.curr` (Rigid–Rigid), `softRigidScratch` (Rigid–Soft), `c.raContacts` (Rigid–Art), and `c.saContacts` (Soft–Art), enabling dry-mode (`nf == 0`) and 4-domain wet-mode monolithic SPD PCG.

### 4.2 Planned Slice 24 Verification Gates (Thermal & Contact Conduction Portion)
- `DTW-1`: 3D rotated heterogeneous dynamic wall (conducting + adiabatic $k_b=0$ + Robin $h_b$ + imposed flux $q''_b$): $< 1\%$ area/power accuracy, exact `0` adiabatic flux, rotational invariance.
- `DTW-2`: Internal heat source $Q_s$ & finite-$C_s$ energy balance (`|dE - dt*Qs|/E0 < 1e-12` f64 / `1e-5` f32).
- `SCC-1`: Dry-mode (`nf = 0`) 2-body & 10-body stiff solid–solid contact conduction + dynamic-to-isothermal contact (`|dE|/E0 < 1e-12` f64 / `1e-5` f32).
- `SCC-2`: CMY (1969) plastic ($F_n^{0.95}$) & Holm/Batchelor–O'Brien Hertzian ($F_n^{1/3}$) scaling + manifold-point-count invariance ($N_c = 1, 4, 20$).
- `SCC-3`: Full 4-domain (`Fluid + Rigid + Soft + Articulation`) monolithic conjugate conduction with exact energy conservation and bitwise `S == T1 == T4 == T8` determinism.

### 4.3 Cartograph Registry Audit
Searched `.cartograph/library/` across all domains (`rg -i "thermal|conduct|contact|porous|permeab|darcy|poroelastic|anisotrop|soft|rigid|wetting" --glob "widget.json"`):
- Matching canonical Nim widgets are `universal-rheology3d-nim` (`v1.4.0`), `universal-pbf-fluid3d-nim` (`v1.8.0`), and `universal-fluid-coupling3d-nim` (`v1.6.0`).
- No separate solid–solid thermal contact widget exists; Build Slice 24 will upgrade these three existing widgets in place (`v1.5.0`, `v1.9.0`, `v1.7.0`) rather than creating duplicates.

---

## 5. References
- Batchelor, G. K., & O'Brien, R. W. (1977). *Thermal or electrical conduction through a granular material*. Proc. R. Soc. Lond. A, 355(1682), 313–333.
- Carslaw, H. S., & Jaeger, J. C. (1959). *Conduction of Heat in Solids* (2nd ed.). Oxford University Press.
- Cleary, P. W., & Monaghan, J. J. (1999). *Conduction modelling using smoothed particle hydrodynamics*. J. Comput. Phys., 148(1), 227–264.
- Cooper, M. G., Mikic, B. B., & Yovanovich, M. M. (1969). *Thermal contact conductance*. Int. J. Heat Mass Transfer, 12(3), 279–300.
- Holm, R. (1958). *Electric Contacts Handbook* (3rd ed.). Springer-Verlag.
- Mikic, B. B. (1974). *Thermal contact conductance; theoretical considerations*. Int. J. Heat Mass Transfer, 17(2), 205–214.
- Vargas, W. L., & McCarthy, J. J. (2001). *Heat conduction in granular materials*. AIChE J., 47(5), 1052–1059.
