# 010 — Soft Bodies (XPBD), Two-Way Rigid–Soft Coupling & Force Fields

*Cycle 9 / Slot 1 research synthesis (2026-12-17). Designs Layer 5 (`src/nim_physics/soft/` and `src/nim_physics/fields/`) with empirical Nim 2.4.4 ARC benchmarks and primary-source verification against Jolt Physics and Macklin/Müller XPBD papers.*

---

## 1. Cartograph Registry & Department Audit

Before designing Layer 5, we searched `.cartograph/departments/` and `.cartograph/library/`:
- **Departments:** only `woodworking` exists locally; no physics/simulation department.
- **Library search** (`rg -L -i "xpbd|soft|cloth|fem|tetra|mesh|spring|field|particle|solver|constraint|physics|deform|verlet" .cartograph/library --glob "widget.json"`):
  - Existing Nim widgets in `universal/`: `universal-aabb3d-nim`, `universal-quat3d-nim`, `universal-fp-state-hash-nim`, `universal-symplectic-integrators-nim`, `universal-rigid-rotation-nim`.
  - **No existing soft-body, XPBD constraint, FEM, or force-field widgets** exist in the registry.
- **Reuse & extraction plan:**
  - Reuse `universal-symplectic-integrators-nim` for conservative particle/field integration benchmarks and Layer 1 math (`Vec3[T]`, `Mat3[T]`, `Quat[T]`, `Aabb[T]`).
  - Planned Cartograph extractions when Layer 5 is built:
    1. `universal-xpbd-constraints-nim` — pure generic `T: SomeFloat` XPBD constraint kernels (distance, signed tetrahedral volume, Stable Neo-Hookean hydrostatic/deviatoric, dihedral bending).
    2. `universal-force-fields-nim` — composable 3D conservative & velocity-dependent force fields (uniform/point gravity, quadratic drag, vortex, buoyancy).

---

## 2. XPBD Formulation & Small Steps vs Multi-Iteration

### 2.1 Core XPBD Equations
*Sources: Macklin, Müller & Chentanez (2016), "XPBD: Position-Based Simulation of Compliant Constrained Dynamics", ACM MIG 2016; Macklin et al. (2019), "Small Steps in Physics Simulation", ACM/EG SCA 2019.*

Given particle positions $x$, inverse masses $M^{-1} = \operatorname{diag}(w_i)$, substep size $h = \Delta t / S$, scalar constraint $C(x) = 0$ with physical compliance $\alpha = 1/k$ (in $\text{m/N}$ for distance constraints), define the time-scaled compliance:
$$
\tilde{\alpha} = \frac{\alpha}{h^2}.
$$
In each Gauss–Seidel projection with accumulated Lagrange multiplier $\lambda$ (initialized to $0$ at the start of every substep):
$$
\Delta \lambda = \frac{-C(x) - \tilde{\alpha}\,\lambda}{\nabla C(x)\,M^{-1}\,\nabla C(x)^T + \tilde{\alpha}}, \qquad
\lambda \leftarrow \lambda + \Delta \lambda, \qquad
\Delta x = M^{-1}\,\nabla C(x)^T\,\Delta \lambda.
$$
After constraint projection, velocities are recovered via first-order BDF:
$$
v \leftarrow \frac{x - x_{\text{prev}}}{h}.
$$

### 2.2 Why Small Steps ($S \times 1$) Beats Multi-Iteration ($1 \times N$)
*Source: Macklin et al. (2019); verified in Jolt `SoftBodyMotionProperties.cpp` (`mSubStepDeltaTime = inDeltaTime / mNumIterations`).*

Running $S$ substeps with $1$ Gauss–Seidel pass per substep (instead of $1$ substep with $S$ iterations):
1. **Eliminates per-constraint $\lambda$ storage** (because $\lambda = 0$ on the single pass per substep, $-C - \tilde{\alpha}\lambda = -C$).
2. **Improves convergence quadratically** for stiff constraints and high mass ratios (error drops as $O(1/S^2)$ rather than $O(1/N)$).
3. **Matches our Layer 3/4 `TGS_Soft` rigid-body substepping** (Note 006: $S = 4$–$20$ substeps per frame without re-running broadphase).

### 2.3 Empirical Verification (Nim 2.4.4, `-d:release --mm:arc`, `float64`)
Benchmark: 10-segment hanging chain ($L_0 = 0.2\,\text{m}$, $m = 0.1\,\text{kg/node}$, $g = 9.81\,\text{m/s}^2$, $k = 1000\,\text{N/m}$, $\alpha = 10^{-3}\,\text{m/N}$, simulated $5\,\text{s}$ at $60\,\text{Hz}$ with viscous damping $4\,\text{s}^{-1}$).
Analytical static equilibrium total elongation:
$$
\Delta L_{\text{exact}} = \sum_{i=1}^{10} \frac{i\,m\,g}{k} = \frac{55 \times 0.1 \times 9.81}{1000} = 0.053955\,\text{m}.
$$

| Configuration | Elongation (m) | Relative Error | Wall Time (300 steps) |
|---|---:|---:|---:|
| `1sub x 10it` (PBD / no $\lambda$) | `0.015370` | `7.151e-01` (71.5% — unphysically stiff) | `0.54 ms` |
| `1sub x 10it` (XPBD with $\lambda$) | `0.051744` | `4.099e-02` (4.10%) | `0.57 ms` |
| `1sub x 40it` (XPBD with $\lambda$) | `0.050475` | `6.449e-02` (6.45%) | `2.21 ms` |
| `10sub x 1it` (Small Steps) | `0.054815` | `1.595e-02` (1.60%) | `0.73 ms` |
| `20sub x 1it` (Small Steps) | `0.054081` | `2.339e-03` (0.23%) | `1.44 ms` |

**Decision:** Default to **Small Steps XPBD** ($S$ substeps $\times$ 1 Gauss–Seidel pass; optional $I > 1$ inner iterations with $\lambda$ accumulation supported for scientific/stiff validation).

---

## 3. `deltaPos` / Local-Origin Precision Architecture

A subtle failure mode of naive XPBD in `float32` worlds is velocity recovery $v = (x - x_{\text{prev}})/h$ far from the world origin: when $|x| \approx 10^6\,\text{m}$ and $h = 1/600\,\text{s}$, $x - x_{\text{prev}}$ loses nearly all mantissa bits.

Following both **Jolt's `SoftBodyMotionProperties`** (which simulates all vertices in local space relative to `mCenterOfMassTransform`) and our **Layer 3 `deltaPos` convention** (Note 006):
- Every `SoftBody[T]` owns a world-space anchor `origin: Vec3[T]` (updated periodically to the body's bounding-box center or CoM).
- All vertex coordinates `localPos[i]`, `prevLocalPos[i]`, and constraint solves operate in **local coordinates** relative to `origin`.
- Colliding rigid-body shapes are transformed into the soft body's local frame once per step (amortized over all $S$ substeps).

### Empirical Verification (Nim 2.4.4, `float32`, 1 s pendulum at $x_0 = 10^6\,\text{m}$ vs `float64` reference)

| Coordinate Scheme | Velocity Error vs `f64` (m/s) | Length Error (m) |
|---|---:|---:|
| World origin (`0 m`) | `3.120e-05` | `2.980e-09` |
| Absolute world coords at `1e6 m` | `3.983e-01` (catastrophic) | `6.858e-05` |
| Local-origin / `deltaPos` at `1e6 m` | `3.120e-05` (exact parity) | `2.980e-09` |

---

## 4. Constraint Library Design

All constraints are generic over `T: SomeFloat` and operate purely on local vertex slices.

### 4.1 Distance (Edge) Constraint
- $C(x_0, x_1) = \|x_1 - x_0\| - L_0$, $\nabla_{x_1} C = \hat{d}$, $\nabla_{x_0} C = -\hat{d}$.
- Compliance $\alpha = 1/k$ (spring) or $\alpha = L_0 / (E A)$ (continuum rod).
- Guard degenerate length $\|x_1 - x_0\| < \varepsilon$.

### 4.2 Tetrahedral Volume Constraint — Signed vs Unsigned Inversion Trap
*Primary source inspected: Jolt `SoftBodyMotionProperties.cpp::ApplyVolumeConstraints`.*

For a positively oriented tetrahedron $(x_0, x_1, x_2, x_3)$ with edges $e_1 = x_1 - x_0$, $e_2 = x_2 - x_0$, $e_3 = x_3 - x_0$ and signed six-fold volume $6V = (e_1 \times e_2) \cdot e_3$:
$$
\nabla_{x_0}(6V) = (x_3 - x_1) \times (x_2 - x_1), \quad
\nabla_{x_1}(6V) = e_2 \times e_3, \quad
\nabla_{x_2}(6V) = e_3 \times e_1, \quad
\nabla_{x_3}(6V) = e_1 \times e_2.
$$

**Critical finding from inspecting Jolt's source:** Jolt writes `c = abs(x1x2.Cross(x1x3).Dot(x1x4)) - mSixRestVolume` without multiplying the gradients by $\operatorname{sign}(6V)$. When a tetrahedron is inverted past $-6V_0$, $c > 0$ drives vertices in the *wrong* direction.

**Empirical verification (Nim 2.4.4, `float64`, unit right tet $6V_0 = +1.0$, 40 projections):**

| Initial $z_3$ (Initial $6V$) | Unsigned `abs(6V) - 6V0` (Jolt) | Signed `6V - 6V0` (`nim-physics`) |
|---|---:|---:|
| `+0.0` (flat) | `+1.0000` | `+1.0000` |
| `-0.8` (mildly inverted) | `+1.0000` | `+1.0000` |
| `-1.0` (exact mirror) | `-1.0000` (trapped inverted!) | `+1.0000` |
| `-1.2` (deeply inverted) | `-2.644e+13` (explodes!) | `+1.0000` |

**Decision:** Always use **signed** $C = 6V - 6V_0$ (with rest winding enforced positive at mesh build time).

### 4.3 Stable Neo-Hookean XPBD (Volumetric Hyperelastic Solids)
*Source: Macklin & Müller (2021), "A Constraint-based Formulation of Stable Neo-Hookean Materials", ACM MIG 2021.*

For engineering/scientific soft bodies parameterized by Lamé constants $(\mu, \lambda)$ from Young's modulus $E$ and Poisson's ratio $\nu$:
$$
\mu = \frac{E}{2(1 + \nu)}, \qquad \lambda = \frac{E\nu}{(1 + \nu)(1 - 2\nu)}.
$$
With deformation gradient $F = D_s D_m^{-1}$ ($D_s = [x_1-x_0,\; x_2-x_0,\; x_3-x_0]$, rest inverse $D_m^{-1}$ precomputed per tet):
- **Hydrostatic constraint:** $C_H = \det(F) - \gamma$ where $\gamma = 1 + \mu/\lambda$, compliance $\alpha_H = 1 / (\lambda V_0)$.
- **Deviatoric constraint:** $C_D = \sqrt{\operatorname{tr}(F^T F)} = \|F\|_F$, compliance $\alpha_D = 1 / (\mu V_0)$.
- Both constraints are $C^\infty$-smooth through $\det(F) = 0$ and naturally un-invert crushed tetrahedra without SVD!

### 4.4 Dihedral Bending & Long-Range Attachments (Cloth / Shells)
*Sources: Bridson et al. (2003); Müller et al. (2007); Kelager et al. (2010); Kim et al. (2012) LRA; Jolt `ApplyDihedralBendConstraints`.*
- Shared edge $e = x_1 - x_0$ with wing vertices $x_2, x_3$ and face normals $n_1 = (x_2 - x_0) \times (x_2 - x_1)$, $n_2 = (x_3 - x_1) \times (x_3 - x_0)$.
- Signed dihedral angle $\theta = \operatorname{atan2}((n_2 \times n_1) \cdot \hat{e},\; n_1 \cdot n_2)$, constraint $C = \theta - \theta_0$.
- Gradients follow Bridson / Strain-Based Dynamics Appendix A (guarding $|e| < \varepsilon$ and $|n_1|^2 |n_2|^2 < \varepsilon^4$).
- **Long-Range Attachments (LRA):** unilateral inequality constraint $\|x_i - x_{\text{pin}}\| \le d_{\max}$ (only projects when exceeded) — gives inextensible cloth look at low substep counts ($S = 4$).

### 4.5 XPBD Constraint Damping (Rayleigh)
*Source: Macklin et al. (2016), Eq. 19.*
Optional per-constraint damping parameter $\beta$ adds $\tilde{\beta} = \beta h^2$ and $\gamma = \tilde{\alpha}\tilde{\beta}/h$:
$$
\Delta \lambda = \frac{-C - \tilde{\alpha}\lambda - \gamma\,\nabla C (x - x_{\text{prev}})}{(1 + \gamma)\,\nabla C M^{-1} \nabla C^T + \tilde{\alpha}}.
$$
Provides physically consistent material damping along the constraint gradient without damping rigid-body translation/rotation of the soft body.

---

## 5. Two-Way Rigid–Soft Coupling

*Sources: Müller et al. (2020), "Detailed Rigid Body Simulation with Extended Position Based Dynamics", SCA 2020 §§3.3–3.6; Jolt `SoftBodyMotionProperties::ApplyCollisionConstraintsAndUpdateVelocities` & `UpdateRigidBodyVelocities` (including Jolt's fix for the missing mass term in Müller 2020 Eq. 31, `matthias-research/pages#29`).*

### 5.1 Coupling Protocol (Aligned with `TGS_Soft`)
For a soft vertex $i$ (local position $x_i$, velocity $v_i$, inverse mass $w_s = 1/m_i$) colliding with a dynamic rigid body $R$ (CoM $x_R$, velocity $v_R$, angular velocity $\omega_R$, inverse mass $w_R$, world inverse inertia $I_R^{-1}$) at contact plane normal $n$ with penetration $d > 0$:
1. **Generalized inverse mass** of rigid body $R$ along $n$ at lever arm $r = x_i - x_R$:
   $$
   w_{R,\text{gen}} = w_R + (r \times n)^T I_R^{-1} (r \times n).
   $$
2. **Position projection:** project soft vertex out of penetration ($x_i \leftarrow x_i + d\,n$) after computing BDF velocity $v_i = (x_i - x_{i,\text{prev}})/h$ (so geometric depenetration does not inject spurious velocity).
3. **Velocity-level normal restitution + Coulomb friction impulse:**
   - Relative velocity $v_{\text{rel}} = v_i - (v_R + \omega_R \times r)$, split into $v_n = (v_{\text{rel}} \cdot n)\,n$ and $v_t = v_{\text{rel}} - v_n$.
   - Normal impulse with restitution threshold ($v_{n,\text{prev}} < -2\|g\|h$): $j_n = -(1 + e)\,v_n / (w_s + w_{R,\text{gen}})$ (clamped non-negative).
   - Tangential friction delta-velocity (Coulomb cone): $\Delta v_t = -v_t \min\!\left(\frac{\mu\,d}{\|v_t\|\,h},\, 1\right)$, impulse $p_t = \Delta v_t / (w_s + w_{R,\text{gen}})$.
   - Total impulse $p = j_n n + p_t$:
     $$
     v_i \leftarrow v_i + w_s\,p, \qquad
     v_R \leftarrow v_R - w_R\,p, \qquad
     \omega_R \leftarrow \omega_R - I_R^{-1}(r \times p).
     $$
4. **Thread-safe rigid writeback:** During soft-body substeps, accumulate $\Delta v_R, \Delta \omega_R$ into a per-colliding-rigid-body scratch record; flush back to `BodyState[T]` at the end of the soft-body step (matches Jolt's `UpdateRigidBodyVelocities`).

### 5.2 Empirical Verification (Nim 2.4.4, `float64`)
Free 3D soft particle ($m_s = 0.5\,\text{kg}$) colliding off-center ($r = (0.3, 0.4, 0)$, $n = (0, 0, 1)$, $e = 0.5$) with free rigid body ($m_r = 2.0\,\text{kg}$, $I = 0.5 I_3$):
- Linear momentum error: `|dP| = 0.000e+00 kg·m/s`
- Angular momentum error: `|dL| = 0.000e+00 kg·m²/s`
- Restitution accuracy: `vRel: -4.6000 -> +2.3000` (ratio `0.500000`, target `0.5`).

---

## 6. Continuous Force Fields Layer (`src/nim_physics/fields/`)

Resolves the Cycle 1 open question on how `Yoshida4` (which takes negative substeps) interacts with force fields:

| Field Category | Examples | Potential $U(x)$? | Valid Integrators |
|---|---|---|---|
| **Conservative** | Uniform gravity, Newtonian point gravity $-GMm\hat{r}/r^2$, Hookean / harmonic well | Yes | `SymplecticEuler`, `VelocityVerlet`, `Yoshida4`, `RK4`, XPBD |
| **Velocity-dependent / Dissipative** | Linear drag $-c v$, quadratic aero drag $-\tfrac{1}{2}\rho C_d A \|v\| v$, buoyancy + drag, Lorentz $q(E + v \times B)$ | No | `SymplecticEuler`, `RK4`, XPBD (explicitly **forbidden** with `Yoshida4`) |

Every field implements a lightweight static/concept interface (no heap closures required in hot loops):
- `isConservative*(f: Field): bool` (compile-time or trait flag).
- `evalForce*[T](f: Field[T]; pos, vel: Vec3[T]; mass: T): Vec3[T]`.
- Optional `evalPotential*[T](f: ConservativeField[T]; pos: Vec3[T]; mass: T): T` for energy invariant tests.

---

## 7. Planned Layer 5 Module API & Numerical Invariant Test Plan

### 7.1 Modules
- `src/nim_physics/soft/types.nim` — `SoftBody[T]` (local-origin `origin`, `localPos`, `prevLocalPos`, `vel`, `invMass`, constraint arrays, graph-colored constraint batches for deterministic parallel Gauss–Seidel).
- `src/nim_physics/soft/constraints.nim` — `solveDistance`, `solveSignedTetVolume`, `solveNeoHookean`, `solveDihedralBend`, `solveLra`.
- `src/nim_physics/soft/xpbd_solver.nim` — Small Steps XPBD loop (`stepSoftBody`), Rayleigh damping, origin recentering.
- `src/nim_physics/soft/coupling.nim` — two-way rigid–soft contact & impulse accumulator.
- `src/nim_physics/fields/fields.nim` — composable conservative & non-conservative 3D force fields.

### 7.2 Quantitative Invariants (Required for Layer 5 Build)
- **S-1 (Compliance independence):** 10-segment hanging chain elongation matches analytical $\sum i m g / k$ within `< 2%` at `10sub x 1it` and `< 0.5%` at `20sub x 1it` in both `float32` and `float64`.
- **S-2 (Large-coordinate precision):** Pendulum at `1e6 m` in `float32` matches world-origin velocity and edge length within `1e-4 m/s` and `1e-6 m`.
- **S-3 (Tetrahedron inversion recovery):** Signed volume & Stable Neo-Hookean constraints un-invert tetrahedra from $6V \in \{-1.2, -1.0, -0.8, 0.0\} \cdot 6V_0$ back to $6V > 0.99\,(6V_0)$ without NaN or blow-up.
- **S-4 (Rest-state & rigid-motion invariance):** Unloaded tet mesh and cloth patch under rigid translation/rotation remain at rest ($\|C\| < 10^{-6}$ in `f32`, $10^{-12}$ in `f64`) and produce zero net internal force/torque.
- **S-5 (Dihedral bend symmetry):** Symmetric folded quad relaxes symmetrically ($|x_2 - x_3|$ symmetry preserved to machine tolerance) and conserves angular momentum.
- **S-6 (Two-way rigid–soft momentum conservation):** Off-center soft–rigid collision conserves $P_{\text{total}}$ and $L_{\text{total}}$ to `< 1e-5` (`f32`) / `< 1e-12` (`f64`) and hits target restitution $e$.
- **S-7 (Determinism & conservative field energy):** Bitwise identical `StateHasher` digest across repeated runs and Debug/Release builds; conservative field + Layer 1 `Yoshida4` / `VelocityVerlet` preserves total energy within Layer 1 drift bounds.
