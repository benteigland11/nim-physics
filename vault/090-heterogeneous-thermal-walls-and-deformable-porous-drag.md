# 090 — Heterogeneous Thermal Wall Properties & Two-Way Porous Darcy–Forchheimer Drag for Soft Bodies & Articulations

**Cycle:** 89 (Slot 1 — Research & Prototype, Build Slice 23 Research Part B)  
**Date:** 2026-12-19  
**Focus:**
1. Per-boundary-particle heterogeneous thermal wall properties ($k_b$, $T_b$, adiabatic $k_b = 0$, Robin convective $h_b$, and imposed heat flux $q''_{\text{imp},b}$) for multi-material crucibles, furnaces, and heat sinks — plus fixing a live integration trap in `applyCoupledThermalImplicitPcg`.
2. Two-way porous Darcy–Forchheimer drag extending Build Slice 22's porous rigid drag (`applyPorousRigidDarcyDrag`) to XPBD deformable soft bodies (`SoftBody[T]`) and Featherstone articulations (`Articulation[T]`) with exact momentum conservation and mathematically guaranteed monotonic energy dissipation.

---

## 1. Cartograph Audit (Before Designing Anything New)

Searched `.cartograph/departments/` (only `woodworking`; no physics department) and `.cartograph/library/` via `rg -l -i "thermal|heat|robin|darcy|porous|forchheimer|wall|crucible|artic|soft" .cartograph/library --glob "widget.json"`.

| Widget ID | Current Version | Existing Capability | Build Slice 23 Planned Upgrade |
|---|---|---|---|
| `universal-rheology3d-nim` | `v1.3.0` | `clearyConductance`, `evalSurfaceHeatFluxJac`, `DarcyPorousDef`, `solveImplicitDarcyForchheimer` | `v1.4.0`: add series Robin–Cleary wall conductance helper (`evalRobinWallConductance`) + Part A `WettingDef` / `evalTripleLineForce` |
| `universal-pbf-fluid3d-nim` | `v1.7.0` | Scalar `staticBoundaryConductivity`, per-particle `staticBoundaryTemp`, `applyThermalImplicitPcg` | `v1.8.0`: per-boundary-particle thermal wall arrays (`k_b`, `h_b`, `q_imp,b`, `n_w`) in `applyThermalImplicitPcg` + Part A `TL-CSS` wetting |
| `universal-fluid-coupling3d-nim` | `v1.5.0` | `applyPorousRigidDarcyDrag` (GS & per-body-$N_B$ Jacobi), `applyCoupledThermalImplicitPcg` | `v1.6.0`: unified static heterogeneous thermal walls inside `applyCoupledThermalImplicitPcg`, two-way porous Darcy–Forchheimer drag for `SoftBody[T]` (GS & per-vertex-$N_v$ Jacobi) and `Articulation[T]` (per-articulation-$N_a$ Jacobi & exact ABA GS) + Part A dynamic-wall `TL-CSS` |

No standalone duplicate widget exists or is needed; all new primitives extend the three existing validated Nim widgets cleanly.

---

## 2. Part 1 — Heterogeneous Thermal Wall Properties (Multi-Material Crucibles, Robin & Flux Walls)

### 2.1 Live Codebase Audit & Hidden Integration Trap Caught
Auditing `src/nim_physics/fluid/pbf_solver.nim` (lines 3899–4171) and `src/nim_physics/fluid/multiphysics_world.nim` (lines 2937–3210) revealed two gaps:
1. **Single Scalar Wall Conductivity:** `PbfFluidSystem[T]` stores `staticBoundaryTemp: seq[T]` per boundary particle, but only a single global scalar `staticBoundaryConductivity: T`. Users cannot model a multi-material crucible (e.g. copper heater $k_b = 400\text{ W/(m}\cdot\text{K)}$, refractory ceramic wall $k_b = 1.5\text{ W/(m}\cdot\text{K)}$, adiabatic lid $k_b = 0$) or Robin convective / imposed-flux wall patches.
2. **Hidden Trap in `applyCoupledThermalImplicitPcg` (`multiphysics_world.nim`):** When `enableSolidThermalCoupling == true` and `dbCount > 0`, `applyCoupledThermalImplicitPcg` couples fluid particles to `ffSlab` (fluid–fluid), `dbSlab` (dynamic solids), and `hasSurfBc` (free surface), **but completely omits `sbSlab` (static thermal walls)**! Any coupled fluid + immersed dynamic solid inside a heated/cooled static tank silently receives zero heat from the static tank walls. Build Slice 23 will unify heterogeneous static thermal walls across **both** `applyThermalImplicitPcg` and `applyCoupledThermalImplicitPcg`.

### 2.2 Mathematical Formulation

#### A. Per-Boundary-Particle Cleary–Monaghan (1999) Dirichlet & Adiabatic Walls
Following Cleary & Monaghan (1999, *J. Comput. Phys.* 148(1), 227–264), each static boundary particle $b$ carries conductivity $k_b \ge 0$ and reference/wall temperature $T_b$:
$$G_{ib}^{\text{cond}} = V_i V_b \, \frac{4 k_i k_b}{k_i + k_b} \left(-\frac{W'(r_{ib})}{r_{ib}}\right) \frac{r_{ib}^2}{r_{ib}^2 + \eta^2}, \qquad \eta^2 = 0.01 h^2$$
- **Adiabatic / Insulated Patch ($k_b = 0$, $h_b = 0$, $q''_{\text{imp},b} = 0$):** $G_{ib}^{\text{cond}} = 0$ identically — exact zero-flux homogeneous Neumann boundary with zero thermal leakage.
- **Backward Compatibility:** When `staticBoundaryConductivityPerParticle` is empty (`len == 0`), fall back to scalar `staticBoundaryConductivity` with zero behavior change.

#### B. Continuum Surface Delta & Series Robin–Cleary Wall Conductance (Ryan et al. 2010; Schwaiger 2008)
For a flat wall at $z = 0$ with outward unit normal $\hat{\mathbf{n}}_w$ into the fluid ($\Omega_f = \{z > 0\}$, $\Omega_b = \{z < 0\}$), integrating $-\nabla_x W(|\mathbf{x}-\mathbf{x}'|)\cdot\hat{\mathbf{n}}_w$ over the fluid and wall half-spaces yields the exact continuum identity:
$$\int_{z>0} \int_{z'<0} \left(-\nabla_x W(|\mathbf{x}-\mathbf{x}'|)\right)\cdot\hat{\mathbf{n}}_w \, d\mathbf{x}' \, d\mathbf{x} = \int_0^\infty \tilde{W}(z)\,dz = \frac{1}{2}$$
where $\tilde{W}(z) = \int_{\mathbb{R}^2} W(\sqrt{\rho^2 + z^2})\,dx\,dy$ is the 1D marginal of $W$.

Thus, for each fluid–wall pair $(i, b)$, the pairwise surface-area element is:
$$A_{ib} = c_{\text{flux}} \, V_i V_b \left(-\frac{W'(r_{ib})}{r_{ib}}\right) \max\!\left(0, (\mathbf{x}_i - \mathbf{x}_b)\cdot\hat{\mathbf{n}}_w\right)$$
or, when `staticBoundaryNormal` is absent (isotropic normal-free fallback):
$$A_{ib}^{\text{iso}} = \frac{1}{\Xi_{\text{iso}}} \, V_i V_b \left(-W'(r_{ib})\right)$$

For a **Robin convective wall** ($h_b > 0$, ambient temperature $T_{\infty,b}$ = `staticBoundaryTemp[b]`), naively applying $G_{ib}^{\text{rob}} = A_{ib} h_b$ directly to fluid particles across the $h = 2\Delta x$ support pins the entire boundary layer to $T_{\infty,b}$ at high Biot numbers ($\text{Bi} = h_w L / k_f \gg 1$), ignoring the fluid half-cell conductive resistance. Instead, combining $G_{ib}^{\text{cond}}$ and $G_{ib}^{\text{rob}}$ in **pairwise harmonic series**:
$$G_{ib}^{\text{eff}} = \frac{G_{ib}^{\text{cond}} \, G_{ib}^{\text{rob}}}{G_{ib}^{\text{cond}} + G_{ib}^{\text{rob}}} = \left(\frac{1}{G_{ib}^{\text{cond}}} + \frac{1}{G_{ib}^{\text{rob}}}\right)^{-1}$$
(using $k_{\text{pair}} = 4 k_i$ — the $k_b \to \infty$ isothermal-interface limit — when $k_b = 0$ and $h_b > 0$, or $k_{\text{pair}} = \frac{4 k_i k_b}{k_i + k_b}$ for a composite solid-wall + external-convection resistance when both $k_b > 0$ and $h_b > 0$):
- Recovers exact Robin flux $q'' = h_b(T_{\infty,b} - T_{\text{wall}})$ as $\text{Bi} \to 0$.
- Recovers exact Cleary–Monaghan Dirichlet conduction as $\text{Bi} \to \infty$ with **zero** boundary-layer pinning error.
- Remains strictly **non-negative and pairwise**, preserving SPD of the implicit $\Delta T$-PCG matrix ($A_{ii} \mathrel{+}= \Delta t \, G_{ib}^{\text{eff}}$, $b_i \mathrel{-}= \Delta t \, G_{ib}^{\text{eff}} (T_i^* - T_b)$) with zero extra neighbor passes!

For an **imposed wall heat flux** $q''_{\text{imp},b}$ (W/m², positive into fluid):
$$b_i \mathrel{+}= \Delta t \, A_{ib} \, q''_{\text{imp},b}$$

### 2.3 Empirical Verification (Nim 2.4.4 Release, `float64`)

#### Discrete Wendland C2 ($h = 2\Delta x$) Wall Flux Constants
| Quantity | Continuum Value | Discrete Lattice Value ($h=2\Delta x$) | Calibrated Prefactor |
|---|---|---|---|
| $\Xi_{w,\text{flux}} = \frac{1}{A}\sum_{i,b} V_i V_b (-\nabla_i W_{ib}\cdot\hat{\mathbf{n}}_w)$ | `0.500000` | `0.491153` (`1.769%` quadrature offset) | $c_{\text{flux}} = 1/\Xi_{w,\text{flux}} = \mathbf{2.036025}$ (continuum `2.0`) |
| $\Xi_{\text{iso}} = \frac{1}{A}\sum_{i,b} V_i V_b (-W'(r_{ib}))$ | — | `0.592824` | $1/\Xi_{\text{iso}} = \mathbf{1.686841}$ |

#### 1D Steady-State Slab Robin Benchmark ($L = 1\text{ m}, N_x = 20, k_f = 10, T_L = 400\text{ K}, T_\infty = 300\text{ K}$)
| Biot Number $\text{Bi}$ | Direct $G^{\text{rob}}$: $T_{\text{end}}$ err | **Series Pair $G^{\text{eff}}$: $T_{\text{end}}$ err** | Series Total $T_{\text{end}}$ err |
|---:|---:|---:|---:|
| `0.1` | `0.26%` | **`0.24%`** | `0.24%` |
| `1.0` | `1.36%` | **`0.73%`** | `0.73%` |
| `10.0` | `2.31%` | **`0.24%`** | `0.24%` |
| `100.0` | `2.48%` | **`0.03%`** | `0.03%` |
| `10000.0` | `2.50%` (`300.010` vs `302.510`) | **`0.00%`** (`302.509` vs `302.510`) | `0.00%` |

- **Imposed flux ($q''_{\text{imp}} = 1000\text{ W/m}^2$):** Calibrated $c_{\text{flux}} = 2.036025$ injects `999.999 W/m²` (`0.000%` error); normal-free $\Xi_{\text{iso}} = 0.592824$ injects `1000.000 W/m²` (`0.000%` error); continuum `2.0` injects `982.305 W/m²` (`1.769%` error).
- **Multi-material harmonic conductance ($k_f = 10$):** Copper ($k_b = 400$) gives $k_{\text{pair}} = 39.024$, ceramic ($k_b = 1.5$) gives $k_{\text{pair}} = 5.217$ (`7.48×` ratio), adiabatic ($k_b = 0$) gives `0.000` identically.

---

## 3. Part 2 — Two-Way Porous Darcy–Forchheimer Drag for Soft Bodies & Articulations

### 3.1 Extending Slice 22's Citardauq Impulse Solver to Deformable Soft Bodies (`MpKindSoft`)
Each dynamic boundary sample $b$ of soft body $s$ belongs to surface triangle `sub = c.dbSubIdx[b]` with vertices `tv = [v0, v1, v2]` and barycentric weights `bw = [b0, b1, b2]` ($\sum_k b_k = 1$, $b_k \ge 0$), sample velocity $\mathbf{v}_b = \sum_{k=0}^2 b_k \mathbf{v}_{v_k}$, and vertex impulse distribution $\Delta\mathbf{v}_{v_k} = w_{v_k} b_k \mathbf{J}_s$ ($\mathbf{J}_s = -\mathbf{J}_f$).

- **Mesh-Resolution Independence:** For each `(fluid i, soft body s)` pair, select the **nearest** boundary sample $b^*(i, s)$ within $r < h$ (deterministic index tie-break on equal $r^2$), ensuring each fluid particle experiences exactly one Darcy–Forchheimer solve per soft body while sampling the exact local deformable velocity $\mathbf{v}_{b^*}$.
- **Per-Vertex Count-Scaled Jacobi Theorem ($\Delta E \le 0$):** Let $N_v$ be the number of unique fluid particles whose nearest sample $b^*(i, s)$ touches vertex $v$ with $b_k > 0$. Define:
  $$w_{\text{soft,Jac}}(b^*) = \sum_{k=0}^2 N_{v_k} \, w_{v_k} \, b_k^2, \qquad w_{\text{eff}} = m_i^{-1} + w_{\text{soft,Jac}}(b^*)$$
  *Proof:* By Cauchy–Schwarz applied independently to each vertex $v$,
  $$\sum_v \frac{1}{2} w_v \left\|\sum_{i \in \mathcal{I}(v)} b_{i,v} \mathbf{J}_i\right\|^2 \le \sum_v \frac{1}{2} w_v N_v \sum_{i \in \mathcal{I}(v)} b_{i,v}^2 \|\mathbf{J}_i\|^2 = \sum_i \frac{1}{2} w_{\text{soft,Jac}}(b^*(i)) \|\mathbf{J}_i\|^2$$
  Therefore $\Delta E \le -\sum_i \frac{s_{0,i}^2 - s_{1,i}^2}{2 w_{\text{eff},i}} \le 0$ unconditionally for any mesh topology, mass ratio, $dt$, or permeability $K > 0$, without global mass lumping.
- **Gauss–Seidel (`useJacobi = false`):** Canonical ascending-$i$ sweep updating `softs[s].vel[v_k]` immediately with $w_{\text{eff}} = m_i^{-1} + \sum_k w_{v_k} b_k^2$ is also strictly dissipative ($\Delta E = \sum_i \Delta E_i \le 0$) and bit-exact deterministic.

#### Empirical Stress Test — Light Porous Tetrahedron (`density = 20`, $m_{\text{soft}} = 0.0267\text{ kg}$, $N_f = 32$, $m_f = 0.05\text{ kg}$, $\alpha_D = 5000$, $\beta_F = 50$, 10 steps, `f64`)
| Mode | $|\Delta \mathbf{P}|$ (N·s) | $E_0 \to E_{10}$ (J) | $\max\Delta E_{\text{step}}$ (J) | Status |
|---|---:|---:|---:|---|
| `Jacobi_Unscaled` ($N_v = 1$) | `4.106e-05` | `3.280 -> 1.170e+23` | **`+1.166e+23`** | **EXPLODED** |
| **`Jacobi_PerVertex` ($N_{v_k}$)** | **`1.832e-15`** | **`3.280 -> 3.22757`** | **`-9.442e-05`** | **MONOTONIC** |
| **`GS` (canonical ascending $i$)** | **`5.661e-16`** | **`3.280 -> 3.22852`** | **`-1.427e-04`** | **MONOTONIC** |

### 3.2 Extending to Featherstone Articulations (`MpKindArt`) — Cross-Link Overshoot Trap Proven!
For articulation $a$, each link $l$ has precomputed operational-space spatial inverse inertia $\mathbf{K}_l = \mathbf{J}_l \mathbf{H}_a^{-1} \mathbf{J}_l^\top$ (`c.artKDiag[a][l]`).
- **Crucial Cross-Link Trap:** Because all links $l \in \{0, \dots, n_L - 1\}$ of articulation $a$ share the coupled generalized inertia matrix $\mathbf{H}_a$, scaling Jacobi by only **per-link** count $N_{a,l}$ fails to bound off-diagonal cross-link coupling $\mathbf{K}_{l, l'}$ ($l \ne l'$) and **injects energy**!
- **Per-Articulation Count-Scaled Jacobi Theorem ($\Delta E \le 0$):** Let $N_a = \sum_{l=0}^{n_L - 1} N_{a,l}$ be the total number of unique `(fluid i, link l)` interactions on articulation $a$. By Cauchy–Schwarz on the global SPD matrix $\mathbf{H}_a^{-1}$:
  $$\frac{1}{2} \left(\sum_{i \in \mathcal{I}_a} \mathbf{J}_{l(i)}^\top \mathbf{f}_i\right)^\top \mathbf{H}_a^{-1} \left(\sum_{i \in \mathcal{I}_a} \mathbf{J}_{l(i)}^\top \mathbf{f}_i\right) \le \frac{1}{2} N_a \sum_{i \in \mathcal{I}_a} \mathbf{f}_i^\top \mathbf{K}_{l(i)} \mathbf{f}_i$$
  Using $w_{\text{eff}} = m_i^{-1} + N_a \, \mathbf{w}_E^\top \mathbf{K}_l \mathbf{w}_E$ guarantees $\Delta E \le 0$ unconditionally across any tree topology, joint type, mass ratio, and permeability, while accumulating impulses into `c.artLinkImp[a][l]` for **one** $O(n_L)$ ABA flush at the end of the pass (instead of $O(N_f n_L)$ per-particle ABA updates in exact GS!).

#### Empirical Proof of Cross-Link Overshoot Trap (6-Link Floating Chain, $m_L = 0.01\text{ kg}$, 1 heavy fluid particle per link $m_f = 10\text{ kg}$, $N_{a,l} = 1$, $N_a = 6$, $\alpha_D = 10^5$, `f64`)
| Mode | $E_0 \to E_1$ (J) | $\Delta E$ (J) | Status |
|---|---:|---:|---|
| `Jacobi_PerLink` ($N_{a,l} = 1$) | `120.00000 -> 122.84148` | **`+2.84148`** | **ENERGY INJECTION!** |
| **`Jacobi_PerArt` ($N_a = 6$)** | **`120.00000 -> 119.88012`** | **`-0.11988`** | **MONOTONIC** |
| **`GS_ExactABA`** | **`120.00000 -> 119.88071`** | **`-0.11929`** | **MONOTONIC** |

#### 4-Link Floating Articulation Conservation Check ($N_f = 16$, $m_f = 0.5\text{ kg}$, $m_L = 0.02\text{ kg}$, 10 steps)
| Precision | Mode | $|\Delta \mathbf{P}|$ (N·s) | $|\Delta \mathbf{L}|$ (N·m·s) | $\max\Delta E_{\text{step}}$ (J) |
|---|---|---:|---:|---:|
| `f64` | `Jacobi_PerArt` | `9.155e-16` | `3.103e-17` | `-2.529e-05` |
| `f64` | `GS_ExactABA` | `4.965e-16` | `7.481e-17` | `-2.445e-04` |
| `f32` | `Jacobi_PerArt` | `1.941e-06` | `2.140e-08` | `-2.480e-05` |
| `f32` | `GS_ExactABA` | `2.384e-07` | `4.017e-08` | `-2.460e-04` |

---

## 4. Draft Build Slice 23 Part B API & Invariant Gates (Ready for Cycle 90 Pre-Flight Freeze)

### Planned API Surface
1. **`src/nim_physics/fluid/rheology.nim` (`universal-rheology3d-nim` v1.4.0):**
   - Constants: `XiWallFluxWendlandC2 = 0.491153`, `XiWallFluxIsoWendlandC2 = 0.592824`.
   - `evalRobinWallConductance*[T: SomeFloat](ki, kb, hb, areaEff, gCondBase: T): T` — pairwise harmonic series conductance combining Cleary–Monaghan conduction and Robin convection (handles adiabatic $k_b=h_b=0$, pure Dirichlet $h_b=0$, pure Robin $k_b=0, h_b>0$ via $k_{\text{pair}}=4k_i$, and composite $k_b>0, h_b>0$).
2. **`src/nim_physics/fluid/pbf_solver.nim` (`universal-pbf-fluid3d-nim` v1.8.0):**
   - Per-boundary-particle optional arrays on `PbfFluidSystem[T]` (empty = legacy scalar fallback, zero overhead):
     - `staticBoundaryConductivityPerParticle*: seq[T]`
     - `staticBoundaryRobinH*: seq[T]`
     - `staticBoundaryImposedFlux*: seq[T]`
     - `staticBoundaryNormal*: seq[Vec3[T]]` (shared with Part A `TL-CSS` wetting!)
   - Helper setters: `setStaticThermalWallProperties*` (batch/per-particle or AABB-region patch setter).
3. **`src/nim_physics/fluid/multiphysics_world.nim` (`universal-fluid-coupling3d-nim` v1.6.0):**
   - Unify static heterogeneous thermal walls into `applyCoupledThermalImplicitPcg` (fixing the live static-wall omission trap).
   - Add `porousSoft*: seq[DarcyPorousDef[T]]`, `porousArtLink*: seq[seq[DarcyPorousDef[T]]]` + setters `setSoftPorousDarcy*`, `setArtLinkPorousDarcy*`, `hasActivePorousAny*`.
   - Extend `applyPorousRigidDarcyDrag` (or add unified `applyPorousSolidDarcyDrag`) with:
     - Soft bodies: nearest-sample-per-(i, s) deduplication, GS & per-vertex-$N_v$ Jacobi (`porousSoftVertCount` scratch, zero steady-state allocs).
     - Articulations: per-(i, a, l) deduplication, per-articulation-$N_a$ Jacobi (default for articulations — $O(n_L)$ single flush) and optional exact ABA GS.

### Proposed Build Slice 23 Part B Invariant Gates
- **`HTW-1` (Multi-Material Crucible & Adiabatic Isolation):** Copper ($k_b = 400$) vs ceramic ($k_b = 1.5$) vs adiabatic ($k_b = 0$) wall patches match exact harmonic conductance ratios and achieve exact `0.0` flux across adiabatic walls (`f64` & `f32`).
- **`HTW-2` (Robin Wall Biot Sweep & Imposed Wall Flux):** 1D slab Robin wall matches analytical $T_{\text{end}}$ within `< 1%` across $\text{Bi} \in \{0.1, 1, 10, 100, 10^4\}$, and imposed wall flux $q''_{\text{imp}}$ conserves total injected power within `< 1%` (both normal-aware and normal-free).
- **`HTW-3` (Coupled Fluid + Immersed Solid + Static Heterogeneous Walls):** `applyCoupledThermalImplicitPcg` with both dynamic solid thermal nodes and heterogeneous static walls converges SPD and conserves energy to machine precision when static walls are adiabatic.
- **`DPD-1` (Porous Soft Body Conservation & Monotonicity):** Light porous XPBD tet/cube in GS and per-vertex-$N_v$ Jacobi conserves $|\Delta\mathbf{P}| \le 10^{-13}$ (`f64`) / `1e-5` (`f32`) with $\Delta E_{\text{step}} \le 0$ unconditionally.
- **`DPD-2` (Porous Multi-Link Articulation Conservation & Cross-Link Stability):** 4-to-6-link floating articulation in per-articulation-$N_a$ Jacobi & exact ABA GS conserves $|\Delta\mathbf{P}|, |\Delta\mathbf{L}| \le 10^{-13}$ (`f64`) / `1e-5` (`f32`) with $\Delta E_{\text{step}} \le 0$ unconditionally.
- **`DPD-3` (Zero-Alloc & Determinism):** `(0, 0)` steady-state allocations (ARC & ORC) and bitwise-exact `S == T1 == T4 == T8`.

---

## 5. References
- Cleary, P. W., & Monaghan, J. J. (1999). *Conduction modelling using smoothed particle hydrodynamics*. Journal of Computational Physics, 148(1), 227–264.
- Ryan, E. M., Tartakovsky, A. M., & Amon, C. (2010). *A novel method for modeling Neumann and Robin boundary conditions in smoothed particle hydrodynamics*. Computer Physics Communications, 181(12), 2008–2023.
- Schwaiger, H. F. (2008). *An implicit corrected SPH formulation for thermal diffusion with linear free surface boundary conditions*. International Journal for Numerical Methods in Engineering, 75(6), 647–671.
- Featherstone, R. (2008). *Rigid Body Dynamics Algorithms*. Springer.
- Macklin, M., Müller, M., Chentanez, N., & Kim, T.-Y. (2014). *Unified Particle Physics for Real-Time Applications*. ACM TOG 33(4), Article 153.
