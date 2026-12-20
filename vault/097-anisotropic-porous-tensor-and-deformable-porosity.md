# 097 — Anisotropic Porous Media (SPD Tensor Permeability K) & Deformable Porosity Feedback K(J)

- **Cycle:** 96 (Slot 0 — Build Slice 25 Research)
- **Date:** 2026-12-20
- **Prototype:** `vault/prototypes/cycle96_anisotropic_porous_proto.nim`
- **Target Modules:** `src/nim_physics/fluid/rheology.nim`, `src/nim_physics/fluid/pbf_solver.nim`, `src/nim_physics/fluid/multiphysics_world.nim`
- **Cartograph Audit:** Checked `.cartograph/departments/` (only `woodworking`; no physics department) and `.cartograph/library/universal/` (31 Nim widgets). No standalone anisotropic porous tensor or deformable Kozeny–Carman/Holmes–Mow widget exists. Build Slice 25 will extend existing validated widgets `universal-rheology3d-nim` (`v1.5.0 -> v1.6.0`), `universal-pbf-fluid3d-nim` (`v1.9.0 -> v1.10.0`), and `universal-fluid-coupling3d-nim` (`v1.7.0 -> v1.8.0`).

---

## 1. Motivation & Physical Scope

Slices 22–23 established isotropic Darcy–Brinkman arrest (`dpkMushyCarmanKozeny`, `dpkConstantPorous`) and two-way rigid/soft/articulation porous Darcy–Forchheimer drag using a scalar permeability $K > 0$ and the 1D Citardauq update. Real engineering, geological, and biomechanical porous media exhibit two essential effects absent from scalar constant-$K$ models:

1. **Anisotropic SPD Permeability Tensor $\mathbf{K}$:** Layered sedimentary rock, woven filter cloth, fibrous composites, heat-exchanger fin banks, and tendon/cartilage matrices have principal permeabilities $(k_1, k_2, k_3) > 0$ spanning $1\text{–}10^6\times$ contrast. Flow driven by $-\nabla p$ does **not** align with $-\nabla p$: it refracts/channels toward the high-permeability principal axis and generates lateral cross-lift impulses on submerged porous bodies.
2. **Deformable Porosity Feedback $\mathbf{K}(\mathbf{F}, J)$:** Compressing a porous sponge, hydrogel, or fibrous mat reduces its pore volume fraction $\phi(J) = 1 - (1 - \phi_0)/J$, driving permeability down by $10\times\text{–}10^5\times$ as the skeleton approaches the pore-collapse compaction limit $J \to (1 - \phi_0)^+$, and inducing deformation anisotropy under uniaxial compression or shear.

---

## 2. Mathematical Formulation & Literature Foundations

### 2.1 Guaranteed-SPD Principal-Axis Permeability Representation
Store body/material-frame permeability via strictly positive principal values $(k_1, k_2, k_3) > 0$ and a unit principal orientation quaternion $q_K \in S^3$ (forming $\mathbf{Q}_0 = \operatorname{mat3}(q_K) \in SO(3)$):
$$\mathbf{K}_0 = \mathbf{Q}_0 \operatorname{diag}(k_1, k_2, k_3) \mathbf{Q}_0^T, \qquad \mathbf{K}_0^{-1} = \mathbf{Q}_0 \operatorname{diag}(k_1^{-1}, k_2^{-1}, k_3^{-1}) \mathbf{Q}_0^T$$
For a rigid body or articulation link with world orientation $q_B$ ($\mathbf{R} = \operatorname{mat3}(q_B)$), world-frame tensors are obtained via $\mathbf{Q} = \mathbf{R}\mathbf{Q}_0$:
$$\mathbf{A}_D = \frac{\mu}{\rho_0} \mathbf{Q} \operatorname{diag}(k_1^{-1}, k_2^{-1}, k_3^{-1}) \mathbf{Q}^T, \qquad \mathbf{G} = \mathbf{Q} \operatorname{diag}(k_1^{-1/3}, k_2^{-1/3}, k_3^{-1/3}) \mathbf{Q}^T$$
Representing $\mathbf{A}_D$ and $\mathbf{G}$ as `SymMat3[T]` (6 unique scalars) guarantees symmetry and positive definiteness by construction (zero risk of user-supplied indefinite tensors).

### 2.2 Knupp & Lage (1995) Variational Tensor Forchheimer Formulation
For anisotropic inertial drag, we compared two tensor generalizations:
- **Form A — Knupp & Lage (1995, *J. Fluid Mech.* 299:97–104) Variational Principle:**
  $$\Phi_F(\mathbf{u}) = \frac{1}{3} C_F \left(\mathbf{u}^T \mathbf{G} \mathbf{u}\right)^{3/2}, \qquad \mathbf{a}_F(\mathbf{u}) = -\nabla_{\mathbf{u}} \Phi_F(\mathbf{u}) = -C_F \sqrt{\mathbf{u}^T \mathbf{G} \mathbf{u}}\, \mathbf{G} \mathbf{u}, \qquad \mathbf{G} = \mathbf{K}^{-1/3}$$
  Dimensional check: $[\mathbf{G}] = \text{m}^{-2/3}$, $[\sqrt{\mathbf{u}^T\mathbf{G}\mathbf{u}}] = \text{m}^{2/3}\text{s}^{-1}$, $[\mathbf{a}_F] = \text{m}/\text{s}^2$. Along any principal axis $\mathbf{e}_i$, $\mathbf{a}_F(u_i\mathbf{e}_i) = -(C_F/\sqrt{k_i})|u_i|u_i\mathbf{e}_i$, and for isotropic $\mathbf{K} = K\mathbf{I}$ it reduces **identically** to $-(C_F/\sqrt{K})|\mathbf{u}|\mathbf{u}$.
  Crucially, $\Phi_F(\mathbf{u})$ is **$C^2$-smooth and strictly convex** with exact **SPD Hessian**:
  $$\nabla^2 \Phi_F(\mathbf{u}) = C_F\left(s_G \mathbf{G} + \frac{(\mathbf{G}\mathbf{u})(\mathbf{G}\mathbf{u})^T}{s_G}\right) \succeq \mathbf{0}, \qquad s_G = \sqrt{\mathbf{u}^T \mathbf{G} \mathbf{u}}$$
- **Form B — Non-Variational Whitaker (1996) / Barree–Conway Form:**
  $\mathbf{a}_F(\mathbf{u}) = -C_F |\mathbf{u}| \mathbf{K}^{-1/2} \mathbf{u}$. Still passive ($\mathbf{u}^T\mathbf{a}_F \le 0$), but its Jacobian $|\mathbf{u}|\mathbf{K}^{-1/2} + (\mathbf{K}^{-1/2}\mathbf{u})\mathbf{u}^T/|\mathbf{u}|$ is **nonsymmetric** and lacks a convex Lyapunov/variational potential. At $k_1/k_2 = 100$ and $45^\circ$ off-axis, Form A produces $|f_A| = 3101.36$ at $77.8^\circ$ vs Form B $|f_B| = 3908.48$ at $84.3^\circ$ (identical at $0^\circ$ and $90^\circ$).

**Decision:** Adopt **Form A (Knupp & Lage 1995)** for guaranteed existence/uniqueness, exact $3\times 3$ SPD Newton-Cholesky Hessian, and unconditional energy passivity.

### 2.3 Coupled 3×3 SPD Reduced-Mass Formulation & Unconditional Passivity
Because anisotropic drag deflects $\mathbf{u}_1$ away from $\mathbf{u}_0$, the two-way fluid–solid coupling requires the full $3\times 3$ SPD effective inverse mass tensor $\mathbf{W}_{\text{eff}}$:
- **Rigid body $B$:** $\mathbf{W}_{\text{eff}} = m_i^{-1}\mathbf{I} + N_B\left(m_B^{-1}\mathbf{I} + [\mathbf{r}]_\times^T \mathbf{I}_B^{-1} [\mathbf{r}]_\times\right)$
- **Soft body triangle:** $\mathbf{W}_{\text{eff}} = \left(m_i^{-1} + \sum_{k=0}^{2} N_{v_k} m_{v_k}^{-1} b_k^2\right)\mathbf{I}$
- **Articulation link $\ell$:** $(\mathbf{W}_{\text{art}})_{pq} = \mathbf{w}_p^T \mathbf{K}_{\text{art},6\times 6}(\ell) \mathbf{w}_q$ using the 3 world basis wrenches $\mathbf{w}_p = \text{worldPointWrenchInLink}(x_W, \mathbf{x}_i, \mathbf{e}_p)$ on existing `c.artKDiag[a][l]` (zero extra ABA calls!).

Setting $\mathbf{M}_{\text{eff}} = \mathbf{W}_{\text{eff}}^{-1} \succ \mathbf{0}$, the backward-Euler impulse $\mathbf{j} = \mathbf{M}_{\text{eff}}(\mathbf{u}_1 - \mathbf{u}_0) = -\Delta t\,m_i(\mathbf{A}_D\mathbf{u}_1 + C_F s_G \mathbf{G}\mathbf{u}_1)$ is the unique stationary point of the strictly convex objective:
$$\Phi(\mathbf{u}) = \frac{1}{2}\mathbf{u}^T\underbrace{(\mathbf{M}_{\text{eff}} + \Delta t\,m_i\mathbf{A}_D)}_{\mathbf{A}_{\text{lin}} \succ \mathbf{0}}\mathbf{u} + \frac{1}{3}\Delta t\,m_i C_F(\mathbf{u}^T\mathbf{G}\mathbf{u})^{3/2} - \mathbf{u}^T\mathbf{M}_{\text{eff}}\mathbf{u}_0$$
**Passivity Proof:** The exact coupled kinetic energy change is:
$$\Delta E_k = \mathbf{j}^T\mathbf{u}_1 - \frac{1}{2}\mathbf{j}^T\mathbf{W}_{\text{eff}}\mathbf{j} = -\Delta t\,m_i\left(\mathbf{u}_1^T\mathbf{A}_D\mathbf{u}_1 + C_F(\mathbf{u}_1^T\mathbf{G}\mathbf{u}_1)^{3/2}\right) - \frac{1}{2}\mathbf{j}^T\mathbf{W}_{\text{eff}}\mathbf{j} \le 0$$
unconditionally for all $\Delta t > 0$, all SPD $\mathbf{K}$, all $C_F \ge 0$, and all solid inertia tensors.

### 2.4 Two Critical Numerical Traps Caught & Solved
1. **Trap A — Linear-Darcy Init Stalls Under Forchheimer Dominance:** Starting Newton from $\mathbf{u}_{\text{lin}} = \mathbf{A}_{\text{lin}}^{-1}\mathbf{M}_{\text{eff}}\mathbf{u}_0$ overshoots by $10^4\times$ when $C_F|\mathbf{u}_0|/\sqrt{K} \gg \alpha_D$, forcing Newton to halve $|\mathbf{u}|$ for $12+$ iterations.
   **Fix (Exact 1D Citardauq Ray Minimization):** Minimize $\Phi(t\,\mathbf{u}_{\text{lin}})$ analytically before Newton:
   $$p = \mathbf{u}_{\text{lin}}^T\mathbf{M}_{\text{eff}}\mathbf{u}_0, \quad q = \Delta t\,m_i C_F(\mathbf{u}_{\text{lin}}^T\mathbf{G}\mathbf{u}_{\text{lin}})^{3/2}, \quad t^* = \frac{2}{1 + \sqrt{1 + 4\,q/p}}, \quad \mathbf{u}^{(0)} = t^*\mathbf{u}_{\text{lin}}$$
   This is **exact in 0 Newton steps** for isotropic media and lands directly inside the quadratic basin for arbitrary $10^6\times$ anisotropy.
2. **Trap B — `float32` Cholesky Conditioning Loss at $k_1/k_2 \ge 10^4$:** In native `float32`, $k_1/k_2 = 10^6$ pushed the 3×3 Cholesky residual to `9.285e-02`.
   **Fix (`float64`-Promoted 3×3 Inner Kernel):** Promoting only the tiny 3×3 `solveAnisoDarcyForchheimerCoupled` inner solve to `float64` (matching Slice 3 EPA and Slice 18 CRBA) reduced the worst-case `float32` residual from `9.285e-02` to `5.124e-09` (**$1.8\times 10^7\times$ improvement**) with zero heap allocations and negligible cost.

### 2.5 Deformable Porosity Feedback $\mathbf{K}(\mathbf{F}, J)$ & Pore-Collapse Guard
For an incompressible solid skeleton with rest porosity $\phi_0 \in (0, 1)$ and local volumetric Jacobian $J = \det(\mathbf{F}) = V/V_0$ (from `SoftBody.tets[t]` via $\mathbf{F} = \mathbf{D}_s\mathbf{D}_m^{-1}$, or surface stretch $J_A = A/A_0$ for thin-shell cloth):
$$\phi(J) = 1 - \frac{1 - \phi_0}{J}$$
- **Kozeny–Carman (Carman 1937; Bear 1972):**
  $$f_{\text{KC}}(J) = \left(\frac{\phi}{\phi_0}\right)^3\left(\frac{1 - \phi_0}{1 - \phi}\right)^2 = \frac{1}{J}\left(\frac{J - (1 - \phi_0)}{\phi_0}\right)^3$$
- **Holmes–Mow (1990, *J. Biomech.* 23:1145–1156):**
  $$f_{\text{HM}}(J) = \left(\frac{J - (1 - \phi_0)}{\phi_0}\right)^\kappa \exp\!\left(\frac{M}{2}(J^2 - 1)\right)$$
- **Pore-Collapse Singularity Guard:** As $J \to (1 - \phi_0)^+$, $\phi \to 0^+$ and $K^{-1} \to +\infty$ (and inverted tets have $J \le 0$). Clamping $J_{\text{eff}} = \max\!\left(J,\, (1 - \phi_0)/(1 - \phi_{\min})\right)$ with configurable $\phi_{\min} \in [10^{-3}, 10^{-1}]$ (default $0.01$) guarantees bounded finite $K_{\min} > 0$, zero `NaN`/`Inf`, and smooth implicit locking to the collapsed skeleton.
- **Spatial Push-Forward vs Co-Rotational Anisotropy (Ateshian & Weiss 2010; Federico & Grillo 2012):**
  Using the unimodular deformation gradient $\hat{\mathbf{F}} = J_{\text{eff}}^{-1/3}\mathbf{F}$:
  $$\mathbf{K}_{\text{spatial}} = f(J)\,\hat{\mathbf{F}}\mathbf{K}_0\hat{\mathbf{F}}^T, \qquad \mathbf{K}_{\text{spatial}}^{-1} = \frac{1}{f(J)}\,\hat{\mathbf{F}}^{-T}\mathbf{K}_0^{-1}\hat{\mathbf{F}}^{-1}$$
  - Exact rotational invariance under $\mathbf{F} = \mathbf{R}$ ($J = 1$).
  - Exact isotropic Kozeny–Carman / Holmes–Mow under $\mathbf{F} = \lambda\mathbf{I}$.
  - Naturally captures **deformation-induced anisotropy** under uniaxial compression ($\mathbf{F} = \operatorname{diag}(1,1,0.7) \implies K_{xx}/K_{zz} = 2.041\times$) with closed-form $\mathbf{K}^{-1}$ (zero SVD needed for Darcy!). When $C_F > 0$ on a sheared deformable body, a deterministic 12-sweep cyclic Jacobi $3\times 3$ symmetric eigensolver extracts exact $\mathbf{G} = \mathbf{K}_{\text{spatial}}^{-1/3}$ to `1.384e-16` (`f64`) / `7.237e-08` (`f32`).
- **Surface-Sample-to-Tet Mapping:** At `bindSoftBody` time, map each boundary triangle sample `sub` once to its owning tet `sampleTetIdx[sub]: int32` ($-1$ for thin-shell cloth) for $O(1)$ zero-alloc runtime $(\mathbf{F}, J)$ evaluation.

### 2.6 Monolithic Anisotropic Darcy–Brinkman Viscosity PCG
In `pbf_solver.nim` and `multiphysics_world.nim`, the existing Weiler (2018) implicit viscosity PCG already stores **$3\times 3$ symmetric diagonal blocks** (`diagXX..diagZZ`). Adding the static/background anisotropic Darcy tensor $m_i\Delta t\mathbf{A}_D$ directly into `diag_ii` preserves exact global SPD symmetry with zero structural changes to the matrix-vector product.

---

## 3. Empirical Verification Summary (`cycle96_anisotropic_porous_proto.nim`)

Compiled with Nim 2.4.4 (`--mm:arc -d:release`), verified in both `float64` and `float32`:

| Experiment | Metric | `float64` | `float32` |
| :--- | :--- | :---: | :---: |
| **E1: Darcy Channeling ($\theta=30^\circ, k_1/k_2=1\dots 1000$)** | Deflection angle ($0^\circ / 26.70^\circ / 29.67^\circ / 29.97^\circ$) steady relErr | `0.000e+00 .. 2.707e-14` | `1.718e-07 .. 8.187e-06` |
| **E1: $SO(3)$ Frame Invariance** | $\|\mathbf{u}_{\text{rot}} - \mathbf{R}\mathbf{u}_{\text{base}}\|/\|\mathbf{u}_{\text{base}}\|$ | `<= 3.592e-16` | `<= 1.620e-07` |
| **E2a: Isotropic Parity vs Citardauq** | Relative velocity error / Newton iters | `9.908e-17` (1 iter) | `1.128e-07` (1 iter) |
| **E2b: 108-Case Stress ($k_1/k_2 \le 10^6, C_F \le 5, |u_0| \le 100$)** | Max Newton iters / max rel residual | `7` / `3.424e-10` | `9` / `5.124e-09` |
| **E2b: Conservation & Passivity (108 cases)** | Max $|\Delta\mathbf{P}|$, $|\Delta\mathbf{L}|$, $\max(\Delta E_k / E_0)$ | `2.11e-16`, `3.35e-16`, `-1.24e-05` | `1.13e-07`, `3.58e-07`, `-1.24e-05` |
| **E3: Kozeny–Carman & Holmes–Mow ($J \in [-0.1, 1.5]$)** | $K(1)/K_0$, pore-collapse clamp at $J \le 0.605$ | `1.0000`, finite `5.74e-06` | `1.0000`, finite `5.74e-06` |
| **E3: Uniaxial Spatial Push-Forward ($\mathbf{F}=\operatorname{diag}(1,1,0.7)$)** | Induced $K_{xx}/K_{zz}$, $|\mathbf{K}\mathbf{K}^{-1}\mathbf{e}_k - \mathbf{e}_k|$ | `2.041x`, `2.220e-16` | `2.041x`, `0.000e+00` |
| **E3: 12-Sweep Cyclic Jacobi 3×3 Eigen** | Reconstruction relative error on sheared $\mathbf{K}$ | `1.384e-16` | `7.237e-08` |
| **E4: Monolithic 3×3 Darcy–Brinkman PCG ($N=64, k_1/k_2=1000$)** | Symmetry relErr / PCG iters / final relRes | `8.747e-16` / `20` / `2.79e-13` | `3.913e-07` / `10` / `2.52e-07` |
| **E5: Rigid 45° Anisotropic Vane ($k_1/k_2=1000$)** | Fluid deflection & rigid cross-lift `vB.y` | `-0.0151 m/s` (6 iters) | `-0.0151 m/s` (6 iters) |
| **E5: Deformable Tet Sponge ($J=1.0 \to 0.7, \phi_0=0.50$)** | Two-way drag impulse amplification ($K_0/K=10.94\times$) | `9.373x` | `9.373x` |

---

## 4. Proposed API Sketch & Slice 25 Test Gates (Preview for Slot 2 Pre-Flight)

- **`rheology.nim` (`universal-rheology3d-nim` v1.6.0):**
  - Extend `DarcyKind` with `dpkAnisotropicPorous`; add `PorosityFeedbackKind = enum { pfkNone, pfkKozenyCarman, pfkHolmesMow }`, `permPrincipal*: Vec3[T]`, `permOrient*: Quat[T]`, `porosityFeedback*: PorosityFeedbackKind`, `porosity0*: T`, `porosityMin*: T`, `hmKappa*: T`, `hmM*: T`, `useSpatialPushForward*: bool` to `DarcyPorousDef[T]` (all zero-overhead defaults preserving 100% backward compatibility with `dpkConstantPorous` and `dpkMushyCarmanKozeny`).
  - Pure kernels: `evalAnisoPorousTensors`, `evalPorosityFeedbackRatio`, `evalDeformedAnisoPorousTensors`, `jacobiSymEigen3`, `solveAnisoDarcyForchheimerCoupled` (`float64`-promoted inner 3×3 Newton-Cholesky with Citardauq ray init).
- **`pbf_solver.nim` (`universal-pbf-fluid3d-nim` v1.10.0) & `multiphysics_world.nim` (`universal-fluid-coupling3d-nim` v1.8.0):**
  - Optional `darcyAlphaTensor*: seq[SymMat3[T]]` lazily allocated only when `hasActiveAnisoDarcy()` is true; folds into existing 3×3 viscosity PCG diagonal blocks.
  - Extend `applyPorousRigidDarcyDrag`, `applyPorousSoftDarcyDrag` (with bind-time `sampleTetIdx`), and `applyPorousArtDarcyDrag` (with 3×3 operational-space $\mathbf{W}_{\text{art}}$ from `c.artKDiag[a][l]`) to dispatch to `solveAnisoDarcyForchheimerCoupled` when `dpkAnisotropicPorous` or `porosityFeedback != pfkNone`.
- **Planned Verification Gates:** `APOR-1` (Darcy channeling refraction & $SO(3)$ invariance), `APOR-2` (Coupled 3×3 Knupp–Lage Newton-Cholesky parity, momentum/angular conservation, passivity across $k_1/k_2 \le 10^6$), `APOR-3` (Deformable Kozeny–Carman / Holmes–Mow sponge compression & pore-collapse clamp), `APOR-4` (Monolithic 3×3 anisotropic Darcy–Brinkman PCG symmetry & convergence).

---

## 5. References
1. **Bear, J. (1972).** *Dynamics of Fluids in Porous Media*. Elsevier / Dover.
2. **Carman, P. C. (1937).** Fluid flow through granular beds. *Trans. Inst. Chem. Eng.*, 15, 150–166.
3. **Holmes, M. H., & Mow, V. C. (1990).** The nonlinear characteristics of soft gels and hydrated connective tissues in ultrafiltration. *J. Biomech.*, 23(11), 1145–1156.
4. **Knupp, P. M., & Lage, J. L. (1995).** Generalization of the Forchheimer-extended Darcy flow model to the tensor permeability case via a variational principle. *J. Fluid Mech.*, 299, 97–104.
5. **Whitaker, S. (1996).** The Forchheimer equation: a theoretical development. *Transport in Porous Media*, 25(1), 27–61.
6. **Ateshian, G. A., & Weiss, J. A. (2010).** Anisotropic hydraulic permeability under finite deformation. *ASME J. Biomech. Eng.*, 132(11), 111004.
7. **Federico, S., & Grillo, A. (2012).** Elasticity and permeability of porous fibre-reinforced materials under large deformations. *Mechanics of Materials*, 44, 58–71.
