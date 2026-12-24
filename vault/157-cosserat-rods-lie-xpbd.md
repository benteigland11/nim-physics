# 157 — 3D Lie-Theoretic XPBD Cosserat Rods (Build Slice 40, Slot 0 Research)

**Cycle:** 156 (Slot 0 — Research, Synthesis, and Vault Building)  
**Target Build Slice:** Build Slice 40 (**Even — Creative Physics Exploration Track**)  
**Date:** 2026-12-23  

---

## 1. Motivation & Problem Statement

After 39 build slices, `nim-physics` covers 0D/3D rigid bodies (`PhysicsWorld[T]`), reduced-coordinate Featherstone ABA articulations, 2D thin-shell cloth (dihedral/isometric bending + ACCD), 3D tetrahedral Stable Neo-Hookean soft bodies, and 3D XPBD-PBF multiphysics fluids. **The glaring geometric gap in the engine's deformable hierarchy is the 1D elastic continuum: 3D Cosserat rods** (cables, ropes, tethers, flexible hoses, surgical sutures, power lines, helical springs, compliant beams, whips, and twisted filaments).

Modeling a flexible cable or slender beam as a chain of rigid bodies with 6-DOF joints suffers from severe mass-ratio conditioning and joint drift under high slenderness ($L/r \gg 100$), while modeling it with 3D tetrahedral meshes requires tiny elements that lock in bending and explode step costs. A dedicated **3D Cosserat rod solver** captures **axial stretch, transverse shear, anisotropic bending, torsion, and arbitrary rest pre-curvature** in a compact 1D SoA representation with $O(N)$ per-iteration cost.

In accordance with the 3:1 alternating hardening/creative loop policy, Build Slice 40 is designed as a **first-class, usable 3D engine capability** rather than an isolated standalone kernel:
- Integrated directly into `PhysicsWorld[T].step()` (and `stepParallel`) with **two-way rigid-body attachments** (3-DOF spherical pin & 6-DOF clamped weld) and **rod–rigid / rod–plane / rod–rod frictional contact**.
- Fully generic over `T: SomeFloat` (`float32` and `float64`), 3D from day 1, bitwise deterministic across thread counts and `ARC`/`ORC`/`SSE2`/`AVX2`, and **zero steady-state heap allocations**.
- Packaged cleanly under Slice 39's `v_link` Nimble layout: extracted as a single atomic Cartograph widget `universal-cosserat-rod3d-nim` v1.0.0 and live-imported from `src/nim_physics/soft/cosserat_rod.nim` via `import cg/universal_cosserat_rod3d_nim/src/cosserat_rod3d_lib` with **zero shadow duplication**.

---

## 2. Deep Physics & Numerical Methods Synthesis

### 2.1 Continuous Cosserat Rod Theory

A 3D Cosserat rod (Antman 2005; Simo & Vu-Quoc 1986; Tobin & Rucker 2026 §6.1) is parameterized by material arc length $s \in [0, L]$ via a centerline curve $\mathbf{p}(s) \in \mathbb{R}^3$ and an orthonormal material director frame $\mathbf{R}(s) = [\mathbf{d}_1(s),\, \mathbf{d}_2(s),\, \mathbf{d}_3(s)] \in SO(3)$, where $\mathbf{d}_3$ aligns with the undeformed centerline tangent and $\mathbf{d}_1, \mathbf{d}_2$ span the principal cross-sectional axes.

The objective (frame-invariant) local **stretch/shear strain** $\mathbf{v}(s) \in \mathbb{R}^3$ and **bending/torsion curvature strain** $\mathbf{u}(s) \in \mathbb{R}^3$ are:
$$
\mathbf{v}(s) = \mathbf{R}(s)^\top \mathbf{p}'(s), \qquad
\mathbf{u}(s) = \mathcal{D}_s(\mathbf{R}(s)) = \lim_{\Delta s \to 0} \frac{\mathbf{R}(s + \Delta s) \boxminus \mathbf{R}(s)}{\Delta s} = (\mathbf{R}(s)^\top \mathbf{R}'(s))^{\vee},
$$
where $v_1, v_2$ are transverse shear strains, $v_3 - 1$ is axial extensional strain, $u_1, u_2$ are principal bending curvatures, and $u_3$ is torsional twist rate (rad/m). With rest pre-curvature $\mathbf{u}^*(s)$ (zero for straight rods, constant non-zero for helical springs or pre-bent rings), the quadratic elastic strain energy is:
$$
U_{\text{rod}} = \frac{1}{2} \int_0^L \Big[ (\mathbf{v} - \mathbf{e}_3)^\top \mathbf{K}^v (\mathbf{v} - \mathbf{e}_3) + (\mathbf{u} - \mathbf{u}^*)^\top \mathbf{K}^u (\mathbf{u} - \mathbf{u}^*) \Big]\, ds,
$$
with diagonal local stiffness matrices:
$$
\mathbf{K}^v = \operatorname{diag}(\kappa G A,\, \kappa G A,\, E A), \qquad
\mathbf{K}^u = \operatorname{diag}(E I_1,\, E I_2,\, G J),
$$
where $E$ is Young's modulus, $G = \frac{E}{2(1+\nu)}$ is shear modulus, $A$ is cross-sectional area, $I_1, I_2$ are principal second moments of area, $J = I_1 + I_2$ is the polar second moment (exact for circular cross-sections; Saint-Venant torsion constant $J_{\text{SV}}$ for elliptical/rectangular ribbons), and $\kappa$ is the Timoshenko shear correction factor (for a solid circular cross-section, Cowper 1966 gives $\kappa = \frac{6(1+\nu)}{7+6\nu}$; raw Cosserat theory uses $\kappa = 1$, and our API will expose $\kappa$ explicitly with Cowper's formula as the circular default).

### 2.2 Discretization Trade-Off Analysis

| Formulation | Primary Reference | DOFs | Strengths | Limitations |
| :--- | :--- | :--- | :--- | :--- |
| **Discrete Elastic Rods (DER)** | Bergou et al. (2008, SIGGRAPH) | Vertices + scalar twist $\theta_j$ (Bishop frame) | Minimal DOFs; exact Kirchhoff inextensible limit | No transverse shear; global/parallel-transport frame updates complicate clamped 6-DOF rigid attachments |
| **Staggered PBD/XPBD Cosserat** | Kugelstadt & Schömer (2016, SCA) | $N+1$ vertex positions + $N$ edge ghost quaternions | Simple scalar updates; fast | Global-frame $\mathbf{C}_S$ mixes axial/shear stiffness; linearized $\mathbf{q} + \Delta\mathbf{q}$ drifts off $SO(3)$; clamping a rod end to a rigid body requires ghost-frame adapters |
| **Direct Tree LDLT Stiff Rods** | Deul et al. (2018, CGF) | Segment rigid bodies + $6\times 6$ banded tree LDLT | Exact stiffness for high-$E$ chains without many iterations | Restricted to tree topologies (closed loops/rings require Lagrange multipliers); heavier per-step $6\times 6$ factorizations |
| **Collocated Lie-Theoretic $SO(3)$ Linear FEM XPBD (1-pt Reduced Gauss)** | **Tobin & Rucker (2026, arXiv:2608.23606v1 §6.3)** | **$N+1$ nodes with full 6-DOF pose $(\mathbf{p}_i, q_i) \in \mathbb{R}^3 \times SO(3)$** | **Zero ghost particles; exact $SO(3)$ midpoint & exp-map updates; separates $\kappa GA$ vs $EA$ and $EI_1, EI_2, GJ$; 1-pt reduced quadrature eliminates shear locking; direct 6-DOF rigid-body clamping; works seamlessly for open chains & closed rings** | Requires careful cancellation-free $SO(3)$ $\log$/$\exp$/$\mathbf{J}_r^{-1}$ Taylor guards for `float32` and red-black or small-step iteration tuning for very high $E$ |

**Selected Architecture:** **Collocated Lie-Theoretic $SO(3)$ Linear FEM XPBD with 1-Point Uniformly Reduced Gauss Quadrature (Tobin & Rucker 2026 §6.3)**, combined with Macklin et al. (2016, 2019) small-steps XPBD compliance and Müller et al. (2020) §3.5 positional Coulomb friction.

### 2.3 Exact Discrete Lie-Theoretic XPBD Equations

#### On-Manifold $SO(3)$ Operations
Representing nodal orientations as unit Hamilton quaternions $q_i \in \mathbb{S}^3$ (double-cover canonicalized via $q_1 \cdot q_2 < 0 \Rightarrow q_2 \leftarrow -q_2$):
- **Boxplus (right body-frame perturbation):** $q \boxplus \boldsymbol{\phi} = q \otimes \exp\!\left(\frac{1}{2}\boldsymbol{\phi}\right)$, where $\exp(\frac{1}{2}\boldsymbol{\phi}) = \left(\frac{\sin(\theta/2)}{\theta}\boldsymbol{\phi},\; \cos(\theta/2)\right)$ with $\theta = \|\boldsymbol{\phi}\|$.
- **Boxminus (relative body-frame rotation vector):** $q_2 \boxminus q_1 = \operatorname{Log}(q_1^{-1} \otimes q_2) = 2\frac{\operatorname{atan2}(\|\mathbf{v}\|, w)}{\|\mathbf{v}\|}\mathbf{v}$ (after canonicalizing $w \ge 0$ so $\theta \in [0, \pi]$).
- **Right Jacobian inverse $\mathbf{J}_r^{-1}(\boldsymbol{\theta})$** (needed for exact $\nabla(q_2 \boxminus q_1)$):
  $$
  \mathbf{J}_r^{-1}(\boldsymbol{\theta}) = \mathbf{I} + \frac{1}{2}[\boldsymbol{\theta}]_\times + \left(\frac{1}{\theta^2} - \frac{1 + \cos\theta}{2\theta\sin\theta}\right)[\boldsymbol{\theta}]_\times^2.
  $$
  For $\theta < 10^{-4}$ (critical for `float32` cancellation safety), use the exact Taylor series:
  $$
  \frac{1}{\theta^2} - \frac{1 + \cos\theta}{2\theta\sin\theta} = \frac{1}{12} + \frac{\theta^2}{720} + \frac{\theta^4}{30240} + O(\theta^6).
  $$

#### 1-Point Uniformly Reduced Element Constraint (Zero Shear Locking)
For element $i$ connecting node $a = i$ and node $b = i+1$ with rest length $\ell_i > 0$, define the relative rotation vector $\boldsymbol{\theta}_i = q_b \boxminus q_a$ and the exact $SO(3)$ midpoint orientation:
$$
q_{\text{mid},i} = q_a \boxplus \frac{1}{2}\boldsymbol{\theta}_i, \qquad \mathbf{R}_{\text{mid},i} = \mathbf{R}(q_{\text{mid},i}).
$$
Evaluating the Cosserat strain energy integral with **1-point Gauss quadrature** ($\tilde{\xi}_0 = \frac{1}{2}$, $w_0 = 1$) provably eliminates **shear locking** at arbitrary slenderness $L/r$ (Simo & Vu-Quoc 1986; Hughes 2000; Tobin & Rucker 2026 §6.3.5) and yields the exact 6-component element constraint:
$$
\mathbf{C}_i = \begin{bmatrix} \mathbf{C}_{v,i} \\ \mathbf{C}_{u,i} \end{bmatrix}
= \begin{bmatrix}
\frac{1}{\ell_i} \mathbf{R}_{\text{mid},i}^\top (\mathbf{p}_b - \mathbf{p}_a) - \mathbf{e}_3 \\
\frac{1}{\ell_i} (q_b \boxminus q_a) - \mathbf{u}_i^*
\end{bmatrix},
$$
with exact XPBD compliance matrix $\boldsymbol{\alpha}_i = (\ell_i \operatorname{diag}(\mathbf{K}^v, \mathbf{K}^u))^{-1}$ and substep-scaled compliance $\tilde{\boldsymbol{\alpha}}_i = \boldsymbol{\alpha}_i / h^2$:
$$
\tilde{\boldsymbol{\alpha}}_{v,i} = \frac{1}{h^2 \ell_i}\operatorname{diag}\!\left(\frac{1}{\kappa G A},\, \frac{1}{\kappa G A},\, \frac{1}{E A}\right), \qquad
\tilde{\boldsymbol{\alpha}}_{u,i} = \frac{1}{h^2 \ell_i}\operatorname{diag}\!\left(\frac{1}{E I_1},\, \frac{1}{E I_2},\, \frac{1}{G J}\right).
$$

#### Row-Sum Lumped Nodal Inertias
Following Tobin & Rucker (2026 §6.3.6), each element $i$ of mass $\rho A \ell_i$ and rotational inertia $\rho \ell_i \operatorname{diag}(I_1, I_2, J)$ distributes half its translational and rotational inertia to each endpoint node (interior node $k$ receives $\frac{1}{2}(\ell_{k-1} + \ell_k)$, open endpoints receive $\frac{1}{2}\ell_0$ or $\frac{1}{2}\ell_{N-1}$; closed rings wrap around). Because the nodal mass matrix $\boldsymbol{\mathcal{M}}$ is diagonal in the local body frame ($m_k^{-1}$ and $\mathbf{J}_k^{-1} = \operatorname{diag}(J_{k,1}^{-1}, J_{k,2}^{-1}, J_{k,3}^{-1})$), every XPBD constraint solve is $O(1)$ per element with zero global matrix assembly.

#### XPBD Update, Damping & Velocity Recovery
For each substep $h = \Delta t / n_{\text{sub}}$:
1. **Predict:** $\tilde{\mathbf{p}}_k = \mathbf{p}_k^n + h \mathbf{v}_k^n + h^2 m_k^{-1} \mathbf{f}_{\text{ext},k}$; $\tilde{q}_k = q_k^n \boxplus (h \boldsymbol{\omega}_k^n + h^2 \mathbf{J}_k^{-1}(\boldsymbol{\tau}_{\text{ext},k} - \boldsymbol{\omega}_k^n \times (\mathbf{J}_k \boldsymbol{\omega}_k^n)))$ (explicit or implicit gyroscopic term for slender-rod stability).
2. **Project (Gauss–Seidel / Red–Black sweeps, resetting $\boldsymbol{\lambda}^{(0)} = \mathbf{0}$ per substep):**
   $$
   \left(\mathbf{J}_c \boldsymbol{\mathcal{M}}^{-1} \mathbf{J}_c^\top + \tilde{\boldsymbol{\alpha}}_c\right)\Delta\boldsymbol{\lambda}_c = -\mathbf{C}_c - \tilde{\boldsymbol{\alpha}}_c \boldsymbol{\lambda}_c,
   $$
   updating $\mathbf{p}_k \leftarrow \mathbf{p}_k + m_k^{-1} \mathbf{J}_{c,p_k}^\top \Delta\boldsymbol{\lambda}_c$ and $q_k \leftarrow q_k \boxplus (\mathbf{J}_k^{-1} \mathbf{J}_{c,q_k}^\top \Delta\boldsymbol{\lambda}_c)$.
3. **Recover velocities:**
   $$
   \mathbf{v}_k^{n+1} = \frac{\mathbf{p}_k^{n+1} - \mathbf{p}_k^n}{h}, \qquad
   \boldsymbol{\omega}_k^{n+1} = \frac{q_k^{n+1} \boxminus q_k^n}{h} \quad (\text{body frame}).
   $$

### 2.4 Verified Primary Citations
1. **Kugelstadt, T. & Schömer, E. (2016).** *"Position and Orientation Based Cosserat Rods."* Proc. ACM SIGGRAPH / Eurographics Symposium on Computer Animation (SCA 2016), pp. 169–178. DOI: `10.5555/2982818.2982842`.
2. **Deul, C., Kugelstadt, T., Weiler, M., & Bender, J. (2018).** *"Direct Position-Based Solver for Stiff Rods."* Computer Graphics Forum, 37(6), 313–324. DOI: `10.1111/cgf.13326`.
3. **Tobin, S. & Rucker, C. (2026).** *"Orientation in Extended Position-Based Dynamics: Application to Rigid Bodies and Cosserat Rods."* arXiv:2608.23606v1 [cs.GR], 21 Aug 2026.
4. **Macklin, M., Müller, M., & Chentanez, N. (2016).** *"XPBD: Position-Based Simulation of Compliant Constrained Dynamics."* Proc. ACM SIGGRAPH Motion in Games (MIG 2016), pp. 49–54; and **Macklin et al. (2019)** *"Small Steps in Physics Simulation"* (SCA 2019).
5. **Müller, M., Macklin, M., Chentanez, N., Jeschke, S., & Kim, T.-Y. (2020).** *"Detailed Rigid Body Simulation with Extended Position Based Dynamics."* Computer Graphics Forum, 39(8), 101–112 (positional Coulomb friction §3.5 & generalized inverse mass coupling).
6. **Bergou, M., Wardetzky, M., Robinson, S., Audoly, B., & Grinspun, E. (2008).** *"Discrete Elastic Rods."* ACM Trans. Graph. (SIGGRAPH 2008), 27(3), Article 63. DOI: `10.1145/1360612.1360662`.
7. **Michell, J. H. (1890).** *"On the stability of a bent and twisted wire."* Messenger of Mathematics, 19, 181–184; and **Goriely, A. (2006).** *"Twisted Elastic Rings and the Rediscoveries of Michell's Instability."* Journal of Elasticity, 84(3), 281–299.
8. **Cowper, G. R. (1966).** *"The Shear Coefficient in Timoshenko's Beam Theory."* ASME Journal of Applied Mechanics, 33(2), 335–340.

---

## 3. Proposed 3D Engine Architecture & `PhysicsWorld.step()` Integration

### 3.1 Module Layout (Zero Shadow Duplication, Slice 39 `v_link` Compliant)
- **NEW Cartograph Widget:** `cg/universal_cosserat_rod3d_nim/src/cosserat_rod3d_lib.nim` (v1.0.0)
  - Self-contained generic `T: SomeFloat` SoA `CosseratRod3D[T]`, $SO(3)$ `expMap`/`logMap`/`rightJacobianInv` (with Taylor guards), 1-point reduced-integration stretch-shear & bend-twist XPBD element solvers, red-black sweep, rod-plane contact + friction, segment-segment closest-point & rod-rod self-contact, analytical builders (`initStraightRod`, `initHelicalRod`, `initCircularRingRod`), and canonical FNV-1a state hash.
- **Engine Wrapper & Coupling:** `src/nim_physics/soft/cosserat_rod.nim`
  - Directly imports `cg/universal_cosserat_rod3d_nim/src/cosserat_rod3d_lib` (zero duplicate math or solver code in `src/`).
  - Provides `RodRigidAttachment[T]` (3-DOF spherical pin & 6-DOF clamped weld between rod node `k` and `BodyHandle` with local offset & local frame) and analytic rod-segment vs `ConvexShape[T]` (`skSphere`, `skBox`, `skCapsule`) narrowphase + two-way momentum-conserving rigid-body impulse transfer.
- **First-Class `PhysicsWorld[T]` Integration (`src/nim_physics/dynamics/world.nim`):**
  - Add `rods*: seq[CosseratRod[T]]`, `rodAttachments*: seq[RodRigidAttachment[T]]`, `rodPlanes*: seq[RodPlane[T]]`, and pre-allocated `rodScratch*: RodWorldScratch[T]` (reserved in `reserveScratch`).
  - Add `addCosseratRod`, `attachRodNodeToBody`, `addRodPlane` helpers.
  - Inside `PhysicsWorld[T].step(dt)` (and `stepParallel`), step all active rods in lockstep with the `TGS_Soft` substep loop (or `rodSubstepsPerWorldSubstep >= 1` inner substeps):
    1. Predict rod node poses $(\tilde{\mathbf{p}}_k, \tilde{q}_k)$ under gravity & external forces.
    2. For each XPBD iteration:
       - Red–black sweep over element stretch-shear & bend-twist constraints (deterministic, zero directional bias).
       - Project `rodAttachments` two-way against `w.arena` rigid bodies (updating both rod node pose and rigid body `pos`/`rot`/`vel`/`angVel` via exact generalized inverse masses, waking sleeping bodies).
       - Project rod-plane, rod-vs-rigid-body (BVH-culled, canonical body-index sorted), and optional rod-vs-rod self-contact (`SpatialHash3D` broadphase, skipping $|i - j| \le 1$) with Müller (2020) §3.5 positional Coulomb friction.
    3. Recover rod velocities $(\mathbf{v}_k, \boldsymbol{\omega}_k)$ and apply optional Rayleigh/velocity damping.
  - Re-export `cosserat_rod` from `src/nim_physics.nim`.

### 3.2 Determinism & Zero-Allocation Guarantees
- **Zero steady-state heap allocations:** All rod SoA arrays (`pos`, `prevPos`, `vel`, `rot`, `prevRot`, `angVel`, `invMass`, `invInertia`, `restLen`, `restCurv`, `lambdaV`, `lambdaU`) and `RodWorldScratch` contact/pair buffers are pre-allocated at init / `reserveScratch`, cleared via `setLen(0)` per substep.
- **Bitwise determinism:** Red–black element ordering + canonical sorted body/segment pair keys + `universal_fp_state_hash_nim` canonical FNV-1a hashing (normalizing `-0.0 -> +0.0`). No non-deterministic hash tables or unordered atomic accumulations.

---

## 4. Cartograph Widget Audit

1. **Departments check (`.cartograph/departments/`):** Only `woodworking` exists; no physics/rods department.
2. **Library search (`.cartograph/library/universal/`):** Ran `rg -l -i "rod|cosserat|darboux|cable|rope|beam|xpbd|quat|capsule|segment" .cartograph/library/universal --glob "widget.json"` across all 36 universal Nim widgets. Returned 10 matches (`universal-quat3d-nim`, `universal-snh-xpbd-nim`, `universal-cloth-bending-nim`, `universal-rigid-rotation-nim`, `universal-swing-twist3d-nim`, `universal-featherstone-aba-nim`, `universal-inertia3d-nim`, `universal-pbf-fluid3d-nim`, `universal-fluid-coupling3d-nim`, `universal-spectral-psd-nim`) and **0 existing rod / Cosserat / Darboux / cable widgets**.
3. **Candidate inspection & reuse decisions:**
   - `universal-fp-state-hash-nim` (live-imported in `src/nim_physics/determinism.nim` since Slice 39): **Reuse** for canonical `cosseratRodStateHash`.
   - `universal-quat3d-nim` (Tier B deferred shadow widget): Inspected `src/quat3d_lib.nim` — provides basic Hamilton quaternion arithmetic (`*`, `conj`, `normalize`, `inverse`), but defines its own `Quat[T]`/`Vec3[T]` and lacks $SO(3)$ `logMap`, `expMap`, and `rightJacobianInv` needed for Lie-theoretic XPBD. `universal-cosserat-rod3d-nim` will expose its own self-contained $SO(3)$ Lie helpers (portable standalone Cartograph widget) while `src/nim_physics/soft/cosserat_rod.nim` wraps it thinly with zero duplicate solver code.
   - `universal-spatial-hash3d-nim` & `universal-aabb3d-nim` (Tier B deferred shadow widgets): Already exposed in `src/nim_physics/soft/spatial_hash.nim` and `src/nim_physics/math/aabb.nim`; **reuse** `SpatialHash3D` for deterministic rod–rod self-contact broadphase.
4. **Planned Slice 40 Cartograph Extraction:**
   - **NEW `universal-cosserat-rod3d-nim` v1.0.0** (generic `T: SomeFloat`, zero-alloc, standalone tests & examples, live-imported from `src/nim_physics/soft/cosserat_rod.nim` via `cg/universal_cosserat_rod3d_nim/src/cosserat_rod3d_lib`).
   - Update Slice 39 Gate 4 coverage ledger in `tests/test_slice39_packaging_and_dedup.nim` from `36` total / `18` live-imported to `37` total / `19` live-imported (keeping `nimble verify_pkg` green).

---

## 5. Preliminary Verification Plan, Benchmarks & Adversarial Sweeps

### 5.1 Analytical & Published Physics Benchmarks
1. **Timoshenko / Euler–Bernoulli Cantilever Beam:** Clamped at $s=0$, tip force $F$ at $s=L$. Verify static tip deflection against exact analytical solution:
   $$
   \delta_{\text{exact}} = \frac{F L^3}{3 E I} + \frac{F L}{\kappa G A}
   $$
   across slenderness ratios $L/r \in \{10, 50, 200, 1000\}$ — directly proving **zero shear locking**!
2. **Saint-Venant Torsion Bar:** Clamped at $s=0$, axial torque $T$ at $s=L$. Verify tip twist $\theta_{\text{exact}} = \frac{T L}{G J}$ and smooth double-cover continuity through $\theta = \pi, 2\pi, 4\pi$.
3. **Exact Gravity Catenary:** Flexible cable pinned at $(-d, 0, 0)$ and $(+d, 0, 0)$ with length $L > 2d$ under gravity $g$. Verify equilibrium centerline matches $y(x) = a \cosh(x/a) - a \cosh(d/a)$ where $2a \sinh(d/a) = L$.
4. **Michell's Twisted Ring Instability (Michell 1890; Goriely 2006):** Closed circular isotropic rod of radius $R$ with Poisson ratio $\nu$ (critical twist $\Theta_{\text{crit}} = 2\pi\sqrt{3}\frac{EI}{GJ} = 2\pi\sqrt{3}(1+\nu)$). For $\nu = 0$ ($\Theta_{\text{crit}} \approx 10.8828\text{ rad} = 1.732\text{ turns}$): verify $1$-turn twisted ring remains planar ($\max |z| \approx 0$), while $2$-turn twisted ring with tiny $10^{-4}$ out-of-plane perturbation buckles into a 3D figure-8 with rod–rod self-contact!
5. **End-to-End `PhysicsWorld[T].step()` Two-Way Rigid Coupling:**
   - **Torsional pendulum:** Heavy rigid box suspended by a clamped Cosserat rod; verify free oscillation period $T_{\text{osc}} = 2\pi\sqrt{I_z L / (G J)}$ and zero-gravity free-recoil linear/angular momentum conservation ($|\Delta \mathbf{P}|, |\Delta \mathbf{L}|$).
   - **Rigid impact on taut cable:** Dynamic rigid sphere dropped onto a pinned horizontal Cosserat rod with Coulomb friction; verify zero tunneling, symmetric deflection, and mechanical energy non-increase.

### 5.2 Adversarial Parameter Sweeps (`float32` & `float64`)
- Extreme slenderness ($L/r \in [5, 1000]$)
- Wide Young's modulus sweep ($E \in [10^4, 10^{10}]\text{ Pa}$)
- Anisotropic ribbon cross-sections ($I_1 / I_2 = 100$)
- Pre-curved helical coil springs ($\mathbf{u}^* \ne \mathbf{0}$) stretched & released
- Large twist angles ($\Theta \in [0, 6\pi]$ crossing $\pm\pi$ double-cover)
- High payload mass ratio ($m_{\text{rigid}} / m_{\text{rod}} \in [0.1, 100]$)
- Determinism & alloc gates: `0 B` steady-state heap delta (ARC & ORC), bitwise `S == T1 == T4 == T8 == ARC SSE2 == ARC AVX2 == ORC SSE2`, `nimble verify_pkg` PASS.

---

## 6. Open Sub-Questions for Cycle 157 (Slot 1)

1. **Block vs. Scalar XPBD Projection:** Compare $3\times 3$ coupled SPD block solves (separately for $\mathbf{C}_v$ and $\mathbf{C}_u$, or $6\times 6$ coupled) against scalar component-wise Gauss–Seidel on high-stiffness cantilevers ($E = 10^9\text{ Pa}$) and anisotropic ribbons ($I_1 / I_2 = 100$) in both `float32` and `float64`.
2. **Exact Analytical Gradients of $\mathbf{R}_{\text{mid}}$:** Derive and finite-difference-verify ($< 10^{-8}$ f64 / $< 10^{-4}$ f32) the exact Lie-group Jacobians $\frac{\partial \mathbf{C}_v}{\partial \mathbf{p}_a}, \frac{\partial \mathbf{C}_v}{\partial \mathbf{p}_b}, \frac{\partial \mathbf{C}_v}{\partial \boldsymbol{\phi}_a}, \frac{\partial \mathbf{C}_v}{\partial \boldsymbol{\phi}_b}$ and $\frac{\partial \mathbf{C}_u}{\partial \boldsymbol{\phi}_a}, \frac{\partial \mathbf{C}_u}{\partial \boldsymbol{\phi}_b}$ including the $\frac{1}{2}\mathbf{J}_r(\frac{1}{2}\boldsymbol{\theta})\mathbf{J}_r^{-1}(\boldsymbol{\theta})$ chain rule on $q_{\text{mid}}$.
3. **Substep Synchronization with `PhysicsWorld.step()`:** Determine whether 1:1 lockstep with `w.cfg.substeps` or an optional `rodSubstepsPerSubstep` multiplier gives the best accuracy/speed trade-off for stiff two-way rigid–rod attachments without double-counting impulses or causing energy gain.
4. **Rod–Rigid & Rod–Rod Contact Narrowphase:** Prototype analytic segment-vs-sphere/box/capsule and segment-vs-segment closest-point contact constraints with Müller (2020) §3.5 friction, and verify stability during Michell's figure-8 snap-through.
5. **Live Slot 1 Prototype:** Build and run `vault/prototypes/cycle157_cosserat_rod_proto.nim` to measure actual errors on all 5 benchmarks, verify `0 B` allocs and `f32`/`f64` hash determinism before Cycle 158 (Slot 2) pre-flight spec freeze.
