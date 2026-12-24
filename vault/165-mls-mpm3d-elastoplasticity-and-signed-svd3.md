# 165 — 3D MLS-MPM Elastoplastic Continuum Mechanics & Exact Signed 3×3 SVD (Cycle 164, Slot 0 — Build Slice 42 Creative Physics Research)

**Date:** 2026-12-24 (UTC) / 2026-12-24 (UTC-6)  
**Cycle:** 164 (Slot 0 — Build Slice 42, Even Creative Physics Exploration Track)  
**Target Build Slice:** Build Slice 42 (Cycle 167, Slot 3)  
**Live Prototype:** `vault/prototypes/cycle164_mls_mpm3d_proto.nim`

---

## 1. Motivation & Engine Capability Gap

Through Build Slice 41, `nim-physics` covers five distinct 3D physics paradigms:
1. Rigid-body dynamics & constraints (`dynamics/`),
2. Reduced-coordinate articulations (`articulation.nim`),
3. Lagrangian mesh soft bodies & cloth (`soft/xpbd.nim`, `soft/thin_shell_ccd.nim`),
4. 1D Lie-theoretic Cosserat rods (`soft/cosserat_rod.nim`, Slice 40),
5. Eulerian–Lagrangian incompressible particle fluids & multiphysics (`fluid/pbf_solver.nim`, `fluid/multiphysics_world.nim`).

The major missing continuum paradigm for general-purpose games, VFX, geotechnical engineering, and scientific computing is **Hybrid Eulerian–Lagrangian Elastoplastic Continuum Mechanics** — specifically the **3D Moving Least Squares Material Point Method (MLS-MPM)** with **Affine Particle-in-Cell (APIC)** momentum transfer and **four unified constitutive models** (Fixed-Corotated hyperelasticity, Snow elastoplasticity, Drucker–Prager granular sand, and Von Mises $J_2$ ductile plasticity) coupled two-way with `PhysicsWorld[T]` rigid bodies.

Unlike Lagrangian tet meshes (which suffer element inversion/tangling under large plastic flow or tearing) and PBF fluids (which model incompressibility + viscosity rather than finite-strain solid elasticity and yield surfaces), MLS-MPM handles arbitrary topology change, automatic self-collision on the background grid, large elasto-plastic deformations, fracture/splitting, and granular slumping in a single unified, cache-friendly solver.

---

## 2. Literature Synthesis & Citations

1. **Hu, Y., Fang, Y., Ge, Z., Qu, Z., Zhu, Y., Pradhana, A., & Jiang, C. (2018).** *A Moving Least Squares Material Point Method with Displacement Discontinuity and Two-Way Rigid Body Coupling.* ACM Transactions on Graphics (SIGGRAPH 2018), 37(4), Article 150. DOI: `10.1145/3197517.3201293`.
   - Eliminates explicit B-spline gradient $\nabla w_{ip}$ evaluations by proving $\nabla w_{ip} = w_{ip}\mathbf{D}_p^{-1}(\mathbf{x}_i - \mathbf{x}_p)$ for quadratic B-splines ($\mathbf{D}_p = \frac{1}{4}h^2\mathbf{I}_3$), fusing internal stress forces and APIC affine momentum into a single P2G transfer matrix $\mathbf{Q}_p = -\frac{4\Delta t V_p^0}{h^2}\boldsymbol{\tau}_p + m_p\mathbf{C}_p$.
2. **Jiang, C., Schroeder, C., Selle, A., Teran, J., & Stomakhin, A. (2015).** *The Affine Particle-In-Cell Method.* ACM Transactions on Graphics (SIGGRAPH 2015), 34(4), Article 51. DOI: `10.1145/2766996`.
   - Stores a per-particle affine velocity matrix $\mathbf{C}_p \in \mathbb{R}^{3\times 3}$ so P2G and G2P conserve both linear momentum $\mathbf{P} = \sum_p m_p\mathbf{v}_p$ and total angular momentum $\mathbf{L} = \sum_p m_p(\mathbf{x}_p \times \mathbf{v}_p) + \sum_p m_p \frac{h^2}{4} (\mathbf{C}_p^T - \mathbf{C}_p)^\vee$ to machine precision without FLIP noise or PIC angular dissipation.
3. **Stomakhin, A., Schroeder, C., Chai, L., Teran, J., & Selle, A. (2013).** *A Material Point Method for Snow Simulation.* ACM Transactions on Graphics (SIGGRAPH 2013), 32(4), Article 102. DOI: `10.1145/2461912.2461948`.
   - Fixed-Corotated hyperelasticity $\mathbf{P}(\mathbf{F}) = 2\mu(\mathbf{F}-\mathbf{R}) + \lambda(J-1)J\mathbf{F}^{-T}$, critical stretch/compression singular-value clamping $\hat{\sigma}_i = \operatorname{clamp}(\sigma_i, 1-\theta_c, 1+\theta_s)$, and exponential hardening $\mu(J_p) = \mu_0 e^{\xi(1-J_p)}, \lambda(J_p) = \lambda_0 e^{\xi(1-J_p)}$.
4. **Klár, G., Gast, T., Pradhana, A., Fu, C., Schroeder, C., Jiang, C., & Teran, J. (2016).** *Drucker–Prager Elastoplasticity for Sand Animation.* ACM Transactions on Graphics (SIGGRAPH 2016), 35(4), Article 103. DOI: `10.1145/2897824.2925906`.
   - St. Venant–Kirchhoff elasticity in Hencky logarithmic strain space $\boldsymbol{\epsilon} = \ln(\boldsymbol{\Sigma})$ with exact closed-form projection onto the Drucker–Prager friction cone $\|\hat{\boldsymbol{\epsilon}}\| \le -\alpha\operatorname{tr}(\boldsymbol{\epsilon})$ where $\alpha = \sqrt{\tfrac{2}{3}}\frac{2\sin\phi_f}{3 - \sin\phi_f}$ and zero-tension cone-tip projection ($\operatorname{tr}(\boldsymbol{\epsilon}) > 0 \implies \boldsymbol{\epsilon}_E = \mathbf{0}$).
5. **Gast, T., Fu, C., Jiang, C., & Teran, J. (2016).** *Implicit-Shifted Symmetric QR Singular Value Decomposition of 3×3 Matrices.* UCLA CAM Report 16-19; and **McAdams, A., Selle, A., Tamstorf, R., Teran, J., & Sifakis, E. (2011).** *Computing the Singular Value Decomposition of 3×3 Matrices with Minimal Branching and Elementary Floating Point Operations.* UW-Madison CS TR-1690.
   - Establishes the signed 3×3 SVD convention $\mathbf{F} = \mathbf{U}\boldsymbol{\Sigma}\mathbf{V}^T$ with $\det(\mathbf{U}) = \det(\mathbf{V}) = +1$ and $\operatorname{sign}(\sigma_3) = \operatorname{sign}(\det\mathbf{F})$, preventing reflection artifacts in polar rotation $\mathbf{R} = \mathbf{U}\mathbf{V}^T$ under severe compression or inversion.
6. **Lajeunesse, E., Monnier, J. B., & Homsy, G. M. (2005).** *Granular slumping on a horizontal surface.* Physics of Fluids, 17(10), 103302.
   - Provides experimental benchmarks for axisymmetric 3D granular column collapse runout $(R_\infty - R_0)/R_0$ and final deposit angle of repose vs. aspect ratio $a = H_0/R_0$ and internal friction angle $\phi_f$.

---

## 3. Core Mathematical Formulation

### 3.1 Exact Signed 3×3 SVD (Cyclic Jacobi + Givens QR)
For any $\mathbf{F} \in \mathbb{R}^{3\times 3}$ (generic `T: SomeFloat`):
1. Scale by $s = \max_{i,j}|F_{ij}|$ (returning $\mathbf{U}=\mathbf{V}=\mathbf{I}, \boldsymbol{\Sigma}=\mathbf{0}$ if $s=0$) to eliminate overflow/underflow in $\mathbf{F}^T\mathbf{F}$.
2. Run up to 12 cyclic Jacobi sweeps on symmetric $\mathbf{A} = \tilde{\mathbf{F}}^T\tilde{\mathbf{F}}$ using the Wilkinson tangent formula $t = \operatorname{sgn}(\tau)/(|\tau| + \sqrt{1+\tau^2})$ to obtain $\mathbf{V} \in SO(3)$.
3. Form $\mathbf{B} = \tilde{\mathbf{F}}\mathbf{V}$, sort columns by descending squared norm while negating the swapped column to preserve $\det(\mathbf{V})=+1$.
4. Apply 3 exact Givens rotations (`hypot`-safe) to zero $B_{10}, B_{20}, B_{21}$, yielding $\mathbf{U} \in SO(3)$ and diagonal $\mathbf{R}$ without ever dividing by $\sigma_i$ (robust on rank-1, rank-2, and zero matrices).
5. Enforce $\sigma_1 \ge \sigma_2 \ge |\sigma_3|$ and $\det(\mathbf{U}) = +1$ by paired column sign flips.

### 3.2 Fused Quadratic B-Spline MLS-MPM Step
On a 3D Eulerian grid with spacing $h = \Delta x$ and origin $\mathbf{x}_0$:
- **Weights:** Base index $\text{base} = \lfloor (\mathbf{x}_p - \mathbf{x}_0)/h - 0.5 \rfloor$, fractional $\mathbf{f} = (\mathbf{x}_p - \mathbf{x}_0)/h - \text{base} \in [0.5, 1.5)^3$, 1D quadratic B-spline $w_0 = \frac{1}{2}(1.5-f)^2$, $w_1 = \frac{3}{4}-(f-1)^2$, $w_2 = \frac{1}{2}(f-0.5)^2$.
- **Fused P2G:**
  $$\mathbf{Q}_p = -\frac{4\Delta t V_p^0}{h^2}\boldsymbol{\tau}_p + m_p\mathbf{C}_p, \qquad m_i \mathrel{+}= w_{ip} m_p, \qquad \mathbf{p}_i \mathrel{+}= w_{ip}(m_p\mathbf{v}_p + \mathbf{Q}_p\mathbf{d}_{ip})$$
  where $\mathbf{d}_{ip} = \mathbf{x}_i - \mathbf{x}_p$.
- **Active-Node Timestamp Grid ($O(N_{\text{active}})$, Zero Allocation):**
  Store `gridM`, `gridP`, `nodeStamp: seq[uint32]`, `activeNodes: seq[int32]`, and monotonic `stepStamp: uint32`. Clearing a substep is $O(1)$ (`inc stepStamp; activeNodes.setLen(0)`), and grid updates + rigid-body impulse exchange iterate strictly over `activeNodes` in deterministic particle-discovery order.
- **Grid Update & G2P:**
  $$\mathbf{v}_i = \frac{\mathbf{p}_i}{m_i} + \Delta t\,\mathbf{g} \quad (+ \text{ boundary & rigid-body impulses})$$
  $$\mathbf{v}_p^{n+1} = \sum_i w_{ip}\mathbf{v}_i, \qquad \mathbf{C}_p^{n+1} = \frac{4}{h^2}\sum_i w_{ip}\mathbf{v}_i\mathbf{d}_{ip}^T, \qquad \mathbf{x}_p^{n+1} = \mathbf{x}_p^n + \Delta t\,\mathbf{v}_p^{n+1}$$
  $$\mathbf{F}_p^{\text{trial}} = (\mathbf{I} + \Delta t\,\mathbf{C}_p^{n+1})\mathbf{F}_p^n, \qquad \mathbf{F}_p^{n+1} = \mathcal{P}(\mathbf{F}_p^{\text{trial}})$$

### 3.3 Unified Constitutive Models (Zero Division by $J$)
1. **Fixed-Corotated Hyperelasticity:** $\boldsymbol{\tau} = \mathbf{P}\mathbf{F}^T = 2\mu(\mathbf{F}-\mathbf{R})\mathbf{F}^T + \lambda(J-1)J\mathbf{I}$ (exact identity $(J\mathbf{F}^{-T})\mathbf{F}^T = J\mathbf{I}$; smooth across $J\le 0$).
2. **Snow (Stomakhin 2013):** $\hat{\sigma}_i = \operatorname{clamp}(\sigma_i, 1-\theta_c, 1+\theta_s)$, $J_p \leftarrow \operatorname{clamp}(J_p \prod \sigma_i/\hat{\sigma}_i, 0.1, 20)$, $\mu = \mu_0 e^{\xi(1-J_p)}$, $\lambda = \lambda_0 e^{\xi(1-J_p)}$, then Fixed-Corotated $\boldsymbol{\tau}$.
3. **Drucker–Prager Sand (Klár 2016):** Hencky $\boldsymbol{\epsilon} = \ln(\max(\boldsymbol{\Sigma}, 10^{-5}))$, return map to cone tip ($\operatorname{tr}\boldsymbol{\epsilon}>0$) or cone wall ($\delta\gamma = \|\hat{\boldsymbol{\epsilon}}\| + \frac{3\lambda+2\mu}{2\mu}\alpha\operatorname{tr}\boldsymbol{\epsilon} > 0$), exact Kirchhoff stress $\boldsymbol{\tau} = \mathbf{U}\operatorname{diag}(2\mu\boldsymbol{\epsilon}_E + \lambda\operatorname{tr}(\boldsymbol{\epsilon}_E)\mathbf{1})\mathbf{U}^T$ (the $\sigma_i$ and $1/\sigma_i$ factors cancel identically).
4. **Von Mises ($J_2$) Ductile Plasticity:** Hencky deviatoric radial return $\|\hat{\boldsymbol{\epsilon}}_E\| \le \sigma_y/(\sqrt{6}\mu)$ with the same Hencky Kirchhoff stress.

### 3.4 CFL Stability Bound
Explicit MLS-MPM requires $\Delta t \le C_{\text{CFL}}\, h / (v_{\max} + c_p)$ with P-wave speed $c_p = \sqrt{(\lambda + 2\mu)/\rho_0}$ and $C_{\text{CFL}} \approx 0.4$. Substepping inside `PhysicsWorld[T].step()` will compute $n_{\text{sub}} = \lceil \Delta t_{\text{world}} / \Delta t_{\text{CFL}} \rceil$ deterministically.

---

## 4. Live Prototype Verification (`cycle164_mls_mpm3d_proto.nim`)

Compiled and run with Nim 2.4.4 (`nim c -r -d:release`) in both `float64` and `float32`:

| Verification Check | `float64` Measured | `float32` Measured | Assessment |
| :--- | :--- | :--- | :--- |
| **Signed 3×3 SVD** (5,008 cases: zero, identity, pure inversion $\mathbf{-I}$, repeated $\sigma$, rank-1, rank-2, $\kappa=10^6$, 5,000 random + near-singular) | `maxRelRec=1.671e-15`, `maxOrthU=1.002e-15`, `maxOrthV=2.252e-15`, `maxDetErr=1.776e-15` | `maxRelRec=7.031e-07`, `maxOrthU=5.541e-07`, `maxOrthV=1.023e-06`, `maxDetErr=9.537e-07` | Machine-epsilon accuracy & exact $SO(3)$ determinants |
| **3D MLS-MPM Off-Center Elastic Cube Collision** (200 steps, free space, `|L0|=1.200`) | `|dP|=8.909e-14`, `|dL|=1.537e-13` ($1.28\times 10^{-13}$ rel.) | `|dP|=1.406e-05`, `|dL|=1.901e-05` ($1.58\times 10^{-5}$ rel.) | Exact APIC linear & angular momentum conservation |
| **Drucker–Prager Cone Return Mapping** (tension & high-shear compression, $\phi_f=30^\circ$) | `tension|tau|=0.000e+00`, `shearConeResidual=2.220e-16` | `tension|tau|=0.000e+00`, `shearConeResidual=-5.960e-08` | Exact zero-tension & cone-wall projection |

---

## 5. Cartograph Audit & Planned Widget Extraction

- **Searched:** `.cartograph/departments/` and `.cartograph/library/` (`rg -l -i "mpm|svd|polar|elastoplastic" .cartograph/library --glob "widget.json"`).
- **Result:** No existing MPM, APIC, or 3×3 Signed SVD widget exists in the Cartograph library (38 universal Nim widgets currently installed).
- **Planned Reuse:** `universal-fp-state-hash-nim` (via `determinism.nim`) for bit-exact `hashMpmSystem` state hashing.
- **Planned Extraction (Build Slice 42):** Extract **NEW** `universal-mls-mpm3d-nim` v1.0.0 (zero external dependencies, generic `T: SomeFloat`, self-contained Signed 3×3 SVD, fused quadratic B-spline MLS-MPM, active-node timestamp grid, all 4 constitutive models, and grid-node rigid-body impulse coupling) -> install into `cg/universal_mls_mpm3d_nim/`, live-import from `src/nim_physics/soft/mls_mpm.nim` (zero shadow duplication), and advance the Gate 4 ledger to **39 total / 21 live-imported**.

---

## 6. Open Questions for Slot 1 (Cycle 165)

1. **Two-Way Rigid-Body ↔ MLS-MPM Coupling:** Derive and prototype exact grid-node SDF + Coulomb-friction impulse exchange for `ckSphere`, rotated `ckBox`, and `ckCapsule` (and heightfield/planes), verifying exact combined rigid + MPM linear & angular momentum conservation in zero-g collision and stability across rigid-to-MPM mass ratios `0.1 .. 100`.
2. **Snow, Von Mises & Granular Column Collapse Validation:** Prototype Snow ball impact/hardening (Stomakhin 2013), Von Mises plastic yielding, and 3D Drucker–Prager granular column collapse across $\phi_f \in \{20^\circ, 30^\circ, 40^\circ\}$ (checking monotonic decrease in runout $(R_\infty-R_0)/R_0$ and monotonic increase in final pile angle of repose against Lajeunesse et al. 2005 / Klár et al. 2016).
3. **Zero-Allocation & Determinism Hygiene:** Verify `0` steady-state heap allocations under `--mm:arc` and `--mm:orc` and bit-exact `step() == stepParallel()` parity when integrated into `PhysicsWorld[T]`.
