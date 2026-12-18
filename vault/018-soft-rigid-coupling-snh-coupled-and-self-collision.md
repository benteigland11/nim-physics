# 018 — Soft–Rigid Two-Way Coupling, Coupled 2×2 SNH Stability & Self-Collision Broadphase

*Cycle 17 (Slot 1 — Research & Synthesis) · Build Slice 5 Window*
*Prototypes: `vault/prototypes/cycle17_coupling_snh_selfcoll_proto.nim`, `vault/prototypes/cycle17_verify_followup.nim`*
*Environment: Nim 2.4.4, GCC 14.2.0, `--mm:arc -d:release`, `-ffp-contract=off`*

---

## 1. Executive Summary

This note resolves the two open numerical anomalies from Cycle 16 (Note 017) and designs the remaining Layer 5 pillars needed for Build Slice 5 (Cycle 19):

1. **SNH Rest-State Drift — Solved to Machine Precision:** Sequential Gauss-Seidel XPBD on Stable Neo-Hookean ($C_D$ then $C_H$) suffers an $O(h^2(\lambda - \tfrac{1}{3}\mu))$ operator-splitting error at rest ($F = I$) because $C_D(I) = \sqrt{3} \neq 0$ and $C_H(I) = -\mu/\lambda \neq 0$ only cancel in their sum. Switching to the **Coupled 2×2 Block XPBD** solve (Macklin & Müller 2021 §3.2) makes $\Delta x \equiv 0$ identically at rest: unloaded 1 m cube drift drops from `1.250e-04 m` to **`5.395e-17 m`** (`float64`) and from `2.285e-03 m` to **`5.099e-08 m`** (`float32`), while preserving identical 17-substep inversion recovery from $-2 \cdot 6V_0$.
2. **Low-$\nu$ Lateral Collapse — Exact Continuum Energy Root Cause:** For Smith et al. (2018) Stable Neo-Hookean with $\gamma = 1 + \mu/\lambda$, the continuum energy difference between total collapse ($F = 0$) and rest ($F = I$) is **$\Psi_{\text{SNH}}(0) - \Psi_{\text{SNH}}(I) = \frac{\lambda - \mu}{2}$**. Because $\lambda < \mu \iff \nu < 0.25$, for **all $\nu < 0.25$ the global energy minimum is $F = 0$ (zero-volume collapse)**, not $F = I$. Thus Build Slice 5 must enforce/document $\nu \in [0.25, 0.499]$ for SNH (or clamp $\lambda_{\text{eff}} = \max(\lambda, \mu)$ when a user requests $\nu < 0.25$).
3. **Two-Way Rigid–Soft Coupling with Layer 3 `TGS_Soft`:** Analytic local-space soft-vertex vs `ConvexShape[T]` narrowphase (`skSphere`, `skBox`, `skCapsule`, plus Layer 2 GJK fallback for `skConvexHull`), coupled to `PhysicsWorld[T]` via Müller (2020) / Jolt generalized inverse mass $w_{R,\text{gen}} = w_R + (r \times n)^T I_R^{-1} (r \times n)$, positional Coulomb friction (interleaved with SNH so upper-layer weight propagates into bottom-vertex normal penetration), and per-body scratch accumulator writeback.
4. **Hybrid Self-Collision Broadphase:** A zero-`Table`, prefix-sum + timestamp-dedup **Flat 3D Spatial Hash Grid** beats `DynamicBvh[T]` by **2.28×–3.09×** for uniform-radius vertex self-collision ($N = 256\text{–}4096$, 100% exact pair match), while `DynamicBvh[T]` (`universal-dynamic-bvh3d-nim`) handles soft–rigid broadphase and heterogeneous-size vertex–triangle broadphase.

---

## 2. Stable Neo-Hookean: Coupled 2×2 Block Solve & Low-$\nu$ Collapse Theorem

*Sources: Smith, Goes & Kim (2018), "Stable Neo-Hookean Flesh Simulation", ACM TOG 37(2); Macklin & Müller (2021), "A Constraint-based Formulation of Stable Neo-Hookean Materials", MIG '21 §§3–4.*

### 2.1 Algebraic Proof: Why Coupled 2×2 Eliminates Rest Drift
Recall the two XPBD constraints for Stable Neo-Hookean ($\Psi = \tfrac{\mu}{2}(\|F\|_F^2 - 3) + \tfrac{\lambda}{2}(\det F - \gamma)^2$, $\gamma = 1 + \mu/\lambda$):
$$
C_D(F) = \|F\|_F, \quad \tilde{\alpha}_D = \frac{1}{\mu V_0 h^2}, \qquad
C_H(F) = \det F - \gamma, \quad \tilde{\alpha}_H = \frac{1}{\lambda V_0 h^2}.
$$
At rest ($F = I$), $C_D(I) = \sqrt{3}$, $C_H(I) = -\mu/\lambda$, and their gradients are **parallel**:
$$
\nabla C_D(I) = \frac{1}{\sqrt{3}} G, \qquad \nabla C_H(I) = G \qquad (G = D_m^{-T}).
$$
- **Sequential Gauss-Seidel** solves $C_D$ and $C_H$ independently with denominators $\frac{1}{3}s + \tilde{\alpha}_D$ and $s + \tilde{\alpha}_H$ (where $s = G M^{-1} G^T$). Their rest displacements only cancel when $\lambda = \frac{1}{3}\mu$ ($\nu = 0.125$); for any other $\nu$, each substep injects an $O(h^2(\lambda - \frac{1}{3}\mu))$ splitting kick.
- **Coupled 2×2 Block XPBD** solves the $2\times 2$ SPD system simultaneously:
$$
\begin{pmatrix}
\nabla C_D M^{-1} \nabla C_D^T + \tilde{\alpha}_D & \nabla C_D M^{-1} \nabla C_H^T \\
\nabla C_H M^{-1} \nabla C_D^T & \nabla C_H M^{-1} \nabla C_H^T + \tilde{\alpha}_H
\end{pmatrix}
\begin{pmatrix} \Delta\lambda_D \\ \Delta\lambda_H \end{pmatrix}
= -\begin{pmatrix} C_D \\ C_H \end{pmatrix}.
$$
Because $\tilde{\alpha}_D, \tilde{\alpha}_H > 0$ and $G M^{-1} G^T \succeq 0$, the $2\times 2$ matrix is **strictly SPD** everywhere (including inverted tets). At $F = I$, letting $u = \frac{1}{\sqrt{3}}\Delta\lambda_D + \Delta\lambda_H$ gives $u\left(1 + (\frac{1}{3}\mu + \lambda)V_0 h^2 s\right) = -\mu V_0 h^2 + \mu V_0 h^2 = 0 \implies u = 0 \implies \Delta x \equiv 0$ identically for all $(\mu, \lambda, h, V_0)$.

### 2.2 Empirical Verification (1 m Cube, 5-tet $n=2$, $E=10^5\,\text{Pa}$, $\nu=0.3$, $S=10$, 1.0 s)

| Test | Precision | Sequential GS | Coupled 2×2 Block | Improvement |
|---|---|---|---|---|
| **A1 Rest drift (unloaded)** | `float64` | `1.250e-04 m` (vol `0.99972380`) | **`5.395e-17 m`** (vol `1.00000000`) | **2.3 × 10¹²×** |
| **A1 Rest drift (unloaded)** | `float32` | `2.285e-03 m` (vol `0.99953598`) | **`5.099e-08 m`** (vol `1.00000000`) | **4.5 × 10⁴×** |
| **A2 Inversion recovery ($-2\cdot 6V_0$)** | `float64` / `float32` | 17 substeps (vol `1.0041`) | **17 substeps** (vol `1.0073`) | Identical speed |

**Decision:** Build Slice 5 uses **Coupled 2×2 Block SNH** as the sole SNH tet solver.

### 2.3 Exact Root Cause of Low-$\nu$ Lateral Collapse ($\nu < 0.25$)
Evaluating $\Psi_{\text{SNH}}(F)$ at $F = I$ vs total collapse $F = 0$:
$$
\Psi_{\text{SNH}}(I) = \frac{\mu^2}{2\lambda}, \qquad
\Psi_{\text{SNH}}(0) = -\frac{3}{2}\mu + \frac{\lambda}{2}\left(1 + \frac{\mu}{\lambda}\right)^2 = \frac{\mu^2}{2\lambda} + \frac{\lambda - \mu}{2}.
$$
Therefore:
$$
\Psi_{\text{SNH}}(0) - \Psi_{\text{SNH}}(I) = \frac{\lambda - \mu}{2} = \frac{E(4\nu - 1)}{4(1+\nu)(1-2\nu)}.
$$
Moreover, along isotropic scaling $F = sI$, $\Psi'(s) = 3s(\lambda s^4 - (\lambda+\mu)s + \mu)$ has $\Psi'(0) = 0$ and $\Psi''(0) = 3\mu > 0$, so **$F = 0$ is always a local minimum**, and for **$\nu < 0.25$ ($\lambda < \mu$) it is strictly lower in energy than $F = I$**:

| $\nu$ | $\lambda / \mu$ | $\Psi(0) - \Psi(I)$ ($E=10^5$) | Frictionless Floor 2 s (`widthX`, `volRatio`) |
|---|---|---|---|
| `0.10` | `0.2500` | `-17045.45 J/m³` | Collapsed (`0.0226 m`, `0.0000`) — both Seq & Coupled |
| `0.20` | `0.6667` | `-6944.44 J/m³` | Meta-stable on 5 cm drop (`0.9727 m`, `0.8287`); collapses on 20 cm drop (Note 017) |
| `0.25` | `1.0000` | `0.00 J/m³` | Degenerate barrier (`0.9979 m`, `0.9358`) |
| `0.30` | `1.5000` | `+9615.38 J/m³` | Globally stable (`1.0144 m`, `0.9594`) |
| `0.45` | `9.0000` | `+137931.03 J/m³` | Globally stable (`1.0379 m`, `0.9942`) |

**Decision for Build Slice 5:** Validate $\nu \in [0.25, 0.499]$ for `smStableNeoHookean` (or clamp $\lambda_{\text{eff}} = \max(\lambda, \mu)$ with a documented warning if $\nu < 0.25$ is requested).

---

## 3. Soft–Rigid Narrowphase & Two-Way Coupling with Layer 3 `TGS_Soft`

*Sources: Müller et al. (2020), "Detailed Rigid Body Simulation with Extended Position Based Dynamics", SCA 2020 §§3.3–3.6; Jolt Physics `SoftBodyMotionProperties::ApplyCollisionConstraintsAndUpdateVelocities` & `UpdateRigidBodyVelocities`.*

### 3.1 Analytic Soft-Vertex vs `ConvexShape[T]` Narrowphase
Soft vertices carry a collision radius $r_v \ge 0$. Transform $p_{\text{world}}$ into rigid local space $p_{\text{loc}} = T_R^{-1} p_{\text{world}}$:
- **`skSphere`:** $d = \|p_{\text{loc}}\|$; hit if $d < R + r_v$, $n_{\text{loc}} = p_{\text{loc}}/d$, $\text{pen} = R + r_v - d$.
- **`skBox`:** clamp $c = \text{clamp}(p_{\text{loc}}, -h_e, h_e)$. If $p_{\text{loc}} \neq c$ (exterior), hit if $\|p_{\text{loc}} - c\| < r_v$; if $p_{\text{loc}} = c$ (interior), push out along the minimum-penetration face axis ($d_x, d_y, d_z$) with $\text{pen} = \min(d_x, d_y, d_z) + r_v$.
- **`skCapsule`:** clamp $y_c = \text{clamp}(p_{\text{loc}}.y, -h_y, h_y)$, closest axis point $a = (0, y_c, 0)$, hit if $\|p_{\text{loc}} - a\| < R_c + r_v$.
- **`skConvexHull`:** reuse Layer 2 `gjkClosestPoints` (with interior fallback via face-plane support if intersecting).

### 3.2 Two-Way Coupling Protocol & Integration Traps Caught
1. **Broadphase:** Query `world.bvh.queryAabb(softAabbExpanded, candIds)` once per frame, sort `candIds` canonically for determinism, and snapshot colliding rigid bodies into a flat `seq[CoupledRigid[T]]` scratch buffer.
2. **Interleaved Positional Contact + Coulomb Friction (Trap Caught!):**
   - Applying friction *only* at the velocity level allowed a soft cube on a $20^\circ$ ramp ($\tan 20^\circ = 0.364$) with $\mu = 0.5$ to creep `0.4671 m` over 1.5 s due to per-substep positional slip.
   - Running only 1 pass of SNH before contact failed to transfer the upper 18 vertices' weight into the 9 bottom vertices' normal penetration, causing $\Delta x_t / \text{pen} > \mu$.
   - **Fix:** Run 2 interleaved passes of `solveSnhCoupled` + positional normal projection per substep, accumulate total normal projection `totalPen[i]`, then apply **Müller (2020) §3.5 positional Coulomb friction** (`if |dxT| < mu * totalPen: x -= dxT else: x -= dxT * min(1, mu * totalPen / |dxT|)`).
   - **Verified on $20^\circ$ ramp (90 frames, $S=10$):** $\mu = 0.5 \implies \text{slideDist} = \mathbf{0.00251\,\text{m}}$ (stuck!), $\mu = 0.2 \implies \text{slideDist} = \mathbf{1.71951\,\text{m}}$ (clean slide!).
3. **Velocity-Level Generalized Inverse Mass & Exact Momentum Conservation (Trap Caught!):**
   - Use $r_{\text{arm}} = x_i - x_R$ (exact vertex position relative to rigid CoM) so $\Delta L = (x_i - (x_R + r_{\text{arm}})) \times p \equiv 0$.
   - Generalized inverse mass: $w_{R,\text{gen}} = w_R + (r_{\text{arm}} \times n)^T I_R^{-1} (r_{\text{arm}} \times n)$.
   - **Verified:** Single 3D off-center impulse (normal + Coulomb friction): **`|dP| = 0.000e+00`**, **`|dL| = 7.972e-17`**.
   - Multi-substep coupled 3D collision with `PhysicsWorld`: `|dP| = 1.566e-13` (`f64`), `8.543e-05` (`f32`); `|dL| = 2.165e-03` (expected $O(h)$ BDF-1 internal-constraint angular momentum drift from $v_i = (x_i - x_{i,\text{prev}})/h$, not coupling error).
   - Rigid box dropped on 1 kg soft cushion (`mR = 1 kg` and `5 kg`, 120 frames): `finite = true`, `maxFloorPen = 0.0000`, stable settling, rigid body woken cleanly on writeback.
   - Bitwise determinism (`StateHasher` FNV-1a): exact match across repeated runs in both `float64` (`0xe4cbb1ba527c70c2`) and `float32` (`0x1c7f9feba5d392e9`).

---

## 4. Soft Self-Collision Broadphase: `DynamicBvh` vs Flat 3D Spatial Hash

Benchmark on folded S-wave cloth sheets ($N \in \{256, 1024, 4096\}$, spacing `0.05 m`, radius `0.028 m`), Nim 2.4.4 ARC `-d:release`:

| Vertices $N$ | `DynamicBvh[f64]` (rebuild + query) | SpatialHash w/ `Table` | **Flat SpatialHash (prefix-sum + timestamp dedup)** | Speedup vs BVH | Exact Pairs & Match |
|---|---|---|---|---|---|
| `256` (16×16) | `0.37 ms` | `0.66 ms` | **`0.16 ms`** | **2.28×** | `590`, `match = true` |
| `1024` (32×32) | `1.60 ms` | `2.17 ms` | **`0.63 ms`** | **2.55×** | `2492`, `match = true` |
| `4096` (64×64) | `7.30 ms` | `13.09 ms` | **`2.37 ms`** | **3.09×** | `10232`, `match = true` |

**Architectural Decision (Hybrid Broadphase):**
- **Uniform-radius vertex–vertex self-collision:** Use the zero-`Table` **Flat 3D Spatial Hash** (deterministic canonical pair sort, $O(N)$ memory, 3× faster than BVH, zero false negatives, skip topologically adjacent vertices within 1-ring or rest distance $< 2r$).
- **Soft–rigid & heterogeneous vertex–triangle broadphase:** Reuse existing Layer 2 `DynamicBvh[T]` (`universal-dynamic-bvh3d-nim`).

---

## 5. Cartograph Registry Audit & Extraction Plan

- **Departments checked (`.cartograph/departments/`):** Only `woodworking` exists; no physics/simulation department.
- **Widgets reused for Build Slice 5 (`.cartograph/library/universal/`):**
  - `universal-dynamic-bvh3d-nim` (via `collision/broadphase.nim`) — soft–rigid & vertex–triangle broadphase.
  - `universal-gjk-epa3d-nim` (via `collision/gjk_epa.nim`) — `skConvexHull` exterior closest-point fallback.
  - `universal-fp-state-hash-nim` (via `determinism.nim`) — bitwise determinism verification.
  - `universal-quat3d-nim`, `universal-aabb3d-nim` (via Layer 0 math).
- **New Cartograph widget extraction candidates for Build Slice 5 (Cycle 19):**
  1. `universal-spatial-hash3d-nim` — generic `T: SomeFloat` deterministic prefix-sum 3D spatial hash grid with timestamp deduplication (zero `Table` allocations, pure `std/`, reusable across particles, fluids, cloth, and point clouds).
  2. `universal-snh-xpbd-nim` — generic `T: SomeFloat` Coupled 2×2 Block Stable Neo-Hookean XPBD tet constraint solver + Kuhn 5-tet mesh builder.

---

## 6. References
- Macklin, M. & Müller, M. (2021). *A Constraint-based Formulation of Stable Neo-Hookean Materials*. ACM SIGGRAPH MIG '21.
- Smith, B., Goes, F. D. & Kim, T. (2018). *Stable Neo-Hookean Flesh Simulation*. ACM Transactions on Graphics, 37(2).
- Müller, M., Macklin, M., Chentanez, N., Jeschke, S. & Kim, T.-Y. (2020). *Detailed Rigid Body Simulation with Extended Position Based Dynamics*. SCA '20 / Computer Graphics Forum.
- Rouwe, J. (2024). *Jolt Physics* — `SoftBodyMotionProperties.cpp` (`ApplyCollisionConstraintsAndUpdateVelocities`, `UpdateRigidBodyVelocities`).
