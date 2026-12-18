# 019 — Force Fields, Singularity-Free Dihedral Bending & Build Slice 5 Pre-Flight

*Cycle 18 (Slot 2 — Research, Synthesis & Pre-Flight) · Build Slice 5 Window*
*Prototype: `vault/prototypes/cycle18_preflight_proto.nim`*
*Environment: Nim 2.4.4, GCC 14.2.0, `--mm:arc -d:release`, `-ffp-contract=off`*

---

## 1. Executive Summary

This pre-flight note closes the remaining open items before Build Slice 5 (Cycle 19) and freezes the complete `src/nim_physics/soft/` and `src/nim_physics/fields/` APIs, calibrated `S-1..S-9` invariants, and Cartograph extraction plan:

1. **Singularity-Free Signed-`atan2` Dihedral Bending (Bridson 2003 / Tamstorf & Grinspun 2013):** Replaces Cycle 16's `acos` formulation (which blew up to `2.971e+09` relative FD error near flat in `float32` via `1/sqrt(1-d^2)`). Using `theta = atan2(dot(n1_hat x n2_hat, e_hat), dot(n1_hat, n2_hat))` with exact geometric gradients eliminates the flat singularity completely: `float32` max FD error drops **$3.4 \times 10^{13}\times$** to **`8.678e-05`** (`float64`: **`2.437e-09`**), and folded-quad relaxation achieves **`symErr = 0.000e+00`** and **`|L| = 0.000e+00`** in both precisions.
2. **Isometric Bending `float32` Anomaly Diagnosed:** Direct comparison of `float32` analytical cotangent gradients against `float64` exact gradients gives **`maxDiff = 2.598e-08`**. Cycle 16's `1.159e+05` `float32` FD discrepancy was purely a finite-difference step-size cancellation artifact (`eps = 1e-6` near `C ≈ 0`), not a gradient bug; at `eps = 1e-3`, FD agrees to `2.939e-05`.
3. **Compile-Time Split Force Fields (`src/nim_physics/fields/fields.nim`):** Separates `ConservativeField[T]` (position-only, exact potential $U(x)$, safe for Layer 1 `stepVerlet` and `stepYoshida4`) from `DissipativeField[T]` (velocity/time-dependent drag, wind, vortex, buoyancy — excluded from `stepYoshida4` at the type level). Verified 100 s conservative `Yoshida4` energy drift **`5.492e-07`**, quadratic drag terminal velocity **`relErr = 6.448e-11`** (`f64`) / **`4.796e-06`** (`f32`), and Archimedes buoyancy equilibrium **`absErr = 0.000e+00`** (`f64`) / **`1.676e-08`** (`f32`).
4. **Build Slice 5 Ready to Ship:** Complete module layout, exact signatures matching Layer 0–3 types (`PhysicsWorld[T]`, `ConvexShape[T]`, `StateHasher`), calibrated `S-1..S-9` pass criteria, and 3 Cartograph widget extractions queued for Cycle 19.

---

## 2. Singularity-Free Signed-`atan2` Dihedral Bending & Isometric Verification

*Sources: Bridson, Marino & Fedkiw (2003), "Simulation of Clothing with Folds and Wrinkles", SCA '03 §4; Tamstorf & Grinspun (2013), "Discrete Bending Forces and Their Jacobians", Graphical Models 75(6).*

### 2.1 Geometric Gradient Without `1/sqrt(1 - d^2)`
For an interior hinge with shared edge $e = p_1 - p_0$, opposite vertices $p_2, p_3$, and triangle area vectors $n_1 = e \times (p_2 - p_0)$ and $n_2 = (p_3 - p_0) \times e$ (both pointing in the same direction when flat):
$$
\theta = \operatorname{atan2}\big((\hat{n}_1 \times \hat{n}_2) \cdot \hat{e},\; \hat{n}_1 \cdot \hat{n}_2\big) \in (-\pi, \pi].
$$
Its exact geometric gradients require no trigonometric denominator and remain finite and smooth through $\theta = 0$ (flat) and $\theta = \pm\pi$:
$$
\nabla_{p_2}\theta = -\frac{\|e\|}{|n_1\|^2} n_1, \qquad
\nabla_{p_3}\theta = -\frac{\|e\|}{|n_2\|^2} n_2,
$$
$$
u_2 = \frac{(p_2 - p_0)\cdot e}{|e\|^2}, \qquad
u_3 = \frac{(p_3 - p_0)\cdot e}{|e\|^2}, \qquad
\nabla_{p_1}\theta = -u_2\nabla_{p_2}\theta - u_3\nabla_{p_3}\theta, \qquad
\nabla_{p_0}\theta = (u_2 - 1)\nabla_{p_2}\theta + (u_3 - 1)\nabla_{p_3}\theta.
$$
By construction, $\sum_{i=0}^3 \nabla_{p_i}\theta = 0$ and $\sum_{i=0}^3 p_i \times \nabla_{p_i}\theta = 0$ (exact linear and angular momentum conservation).

### 2.2 Empirical Verification (`vault/prototypes/cycle18_preflight_proto.nim`)

Tested on skewed non-orthogonal hinges across $\theta \in \{0, 10^{-5}, 10^{-3}, 0.25, \pi/4, \pi/2, 2.5, -\pi/4\}$ and on a symmetric folded quad relaxing over 1 s ($S = 10$, $\alpha = 10^{-2}$):

| Precision | Max Rel FD Error | `max\|Σg\|` | `max\|Σ p×g\|` | Folded Quad `symErr` | Folded Quad `\|P\|` | Folded Quad `\|L\|` |
|---|---|---|---|---|---|---|
| `float64` | **`2.437e-09`** | `2.384e-16` | `4.578e-16` | **`0.000e+00`** | `4.996e-13` | **`0.000e+00`** |
| `float32` | **`8.678e-05`** | `1.333e-07` | `1.999e-07` | **`0.000e+00`** | `5.364e-05` | **`0.000e+00`** |

Isometric bending `float32` check:
- `float32` analytical gradient vs `float64` exact gradient: **`maxDiff = 2.598e-08`**.
- `float32` FD relative error vs step size: `eps = 1e-6` → `5.993e-03`, `eps = 1e-4` → `3.947e-03`, `eps = 1e-3` → **`2.939e-05`** (confirming Cycle 16's `1.159e+05` was purely `f32` FD cancellation near flat `C ≈ 0`).

**Decision:** Build Slice 5 ships **both** `solveIsometricBend` (default for flat-rest cloth — ~2.3× faster) and `solveDihedralBend` (singularity-free signed-`atan2` — required for curved-rest shells and arbitrary rest angles $\theta_0 \neq 0$).

---

## 3. Force Fields: Conservative vs Dissipative Architecture

*Sources: Yoshida (1990), "Construction of higher order symplectic integrators", Physics Letters A 150(5–7); Note 002 & Note 010 §6.*

Because `stepYoshida4` executes a **negative substep** ($d_2 = w_0 \approx -1.7024\,h < 0$), passing any velocity-dependent or dissipative force field to it injects artificial energy (negative drag) and breaks stability. Build Slice 5 enforces this separation at the **type level** in `src/nim_physics/fields/fields.nim`:

- **`ConservativeField[T]`** (position-only $a(x) = -\nabla U(x)$, carries exact analytical `evalPotential(f, x): T`):
  - `cfUniformGravity`: `g: Vec3[T]`, $U(x) = -g \cdot x$
  - `cfPointGravity`: `center: Vec3[T]`, `gm: T`, `softeningSq: T`, $a(x) = -\frac{GM}{(|r|^2 + \epsilon^2)^{3/2}} r$, $U(x) = -\frac{GM}{\sqrt{|r|^2 + \epsilon^2}}$
  - `cfHarmonicWell`: `center: Vec3[T]`, `stiffnessPerMass: T`, $a(x) = -k(x - c)$, $U(x) = \tfrac{1}{2} k |x - c|^2$
  - `CompositeConservativeField[T]`: `fields: seq[ConservativeField[T]]` (sums `evalAccel` and `evalPotential`).
  - Helpers `stepParticleVerlet[T]` and `stepParticleYoshida4[T]` accept **only** `ConservativeField[T]` or `CompositeConservativeField[T]`.
- **`DissipativeField[T]`** (velocity-, mass-, volume-, or time-dependent; **never** accepted by `Yoshida4`):
  - `dfLinearDrag`: $a = -c_1 (v - v_{\text{flow}})$
  - `dfQuadraticDrag`: $F = -\tfrac{1}{2}\rho C_d A |v - v_{\text{wind}}|(v - v_{\text{wind}})$
  - `dfVortex`: tangential swirl + radial inflow around axis
  - `dfBuoyancyPlane`: fluid plane `(planeNormal, planeOffset)`, `fluidDensity`, `linearDrag`, `quadDrag` (computes submerged fraction and applies Archimedes upward force + submerged fluid drag)
  - `CompositeDissipativeField[T]`: composable list applied inside `PhysicsWorld[T]` (pre-step force accumulation) and `SoftBody[T]` (per-substep external acceleration).

### 3.1 Empirical Verification (`vault/prototypes/cycle18_preflight_proto.nim`)

| Benchmark | Metric | `float64` | `float32` |
|---|---|---|---|
| **Conservative 3D Plummer + Harmonic (100 s, $h=0.01$)** | `max\|ΔE/E₀\|` Symplectic Euler | `2.841e+00` | `2.843e+00` |
| **Conservative 3D Plummer + Harmonic (100 s, $h=0.01$)** | `max\|ΔE/E₀\|` Velocity Verlet | `2.014e-02` | `2.203e-02` |
| **Conservative 3D Plummer + Harmonic (100 s, $h=0.01$)** | `max\|ΔE/E₀\|` **Yoshida4** | **`5.492e-07`** | `8.036e-03` |
| **Dissipative Quadratic Drag + Gravity (10 s)** | Terminal velocity `relErr` vs $v_t\tanh(gt/v_t)$ | **`6.448e-11`** | **`4.796e-06`** |
| **Archimedes Buoyancy + Fluid Drag (20 s)** | Equilibrium depth `absErr` vs $y_{\text{eq}}$ | **`0.000e+00`** | **`1.676e-08`** |

---

## 4. Build Slice 5 Pre-Flight API Spec (Cycle 19)

All modules are generic over `T: SomeFloat` (`float32` & `float64`), zero hidden globals, deterministic canonical iteration order, and re-exported from `src/nim_physics.nim`.

### 4.1 Module Map
| Module | Responsibility | Key Exports |
|---|---|---|
| `src/nim_physics/soft/mesh.nim` | Tet & cloth mesh builders, validation, topology extraction | `TetMesh[T]`, `ClothMesh[T]`, `EdgeConstraint[T]`, `HingeConstraint[T]`, `boxTetMesh` (5-tet Kuhn default, 6-tet option), `clothGrid`, `validateTetMesh`, `computeIsometricQ` |
| `src/nim_physics/soft/spatial_hash.nim` | Deterministic zero-`Table` 3D spatial hash for uniform-radius self-collision | `SpatialHash3D[T]`, `initSpatialHash3D`, `rebuild`, `queryPairs` (prefix-sum + timestamp dedup, canonically sorted `(int32, int32)` pairs) |
| `src/nim_physics/soft/constraints.nim` | Pure XPBD constraint projectors | `solveDistance`, `solveSignedTetVolume`, `solveStableNeoHookeanCoupled` (2×2 block, $\gamma = 1 + \mu/\lambda$, $\nu \ge 0.25$ guard / $\lambda_{\text{eff}} = \max(\lambda, \mu)$), `solveDihedralBend` (signed-`atan2`), `solveIsometricBend`, `solveLra` |
| `src/nim_physics/soft/soft_body.nim` | Local-origin soft-body state & lifecycle | `SoftBody[T]` (`origin`, `localPos`, `prevLocalPos`, `vel`, `invMass`, `vertexRadius`, `tets`, `edges`, `hinges`, `lra`, `snhMu`, `snhLambda`, `snhGamma`), `initTetSoftBody`, `initClothSoftBody`, `worldPos`, `setWorldPos`, `pinVertex`, `recenterOrigin`, `computeWorldAabb`, `hashSoftBody` |
| `src/nim_physics/soft/xpbd.nim` | Small Steps XPBD loop, damping, plane/self contact | `SoftPlane[T]`, `SoftSolverConfig[T]` (`substeps = 10`, `contactPasses = 2`, `velDamping`, `enableSelfCollision`, `friction`), `stepSoftBody` (interleaved SNH + plane projection + Müller 2020 positional Coulomb friction + self-collision) |
| `src/nim_physics/soft/coupling.nim` | Analytic soft-vertex vs `ConvexShape[T]` narrowphase & two-way `PhysicsWorld[T]` coupling | `SoftVertexContact[T]`, `testVertexVsShape` (`skSphere`, `skBox`, `skCapsule`, Layer 2 GJK fallback for `skConvexHull`), `applyTwoWayVertexImpulse`, `stepSoftWithWorld[T]` (BVH broadphase, canonical body sort, generalized inverse mass, rigid wake & writeback) |
| `src/nim_physics/fields/fields.nim` | Composable conservative & dissipative 3D force fields | `ConservativeField[T]`, `CompositeConservativeField[T]`, `evalAccel`, `evalPotential`, `stepParticleVerlet`, `stepParticleYoshida4`, `DissipativeField[T]`, `CompositeDissipativeField[T]`, `evalDissipativeForce`, `applyFieldToSoftBody`, `applyFieldToWorld` |

---

## 5. Calibrated Quantitative Invariants (`tests/test_soft_and_fields.nim`)

Every invariant runs for both `float32` and `float64`, verified under `--mm:arc`, `--mm:orc`, and `-d:release` (with `-ffp-contract=off` from `config.nims`):

| ID | Invariant | `float64` Pass Bound | `float32` Pass Bound |
|---|---|---|---|
| **S-1** | **Compliance independence:** 10-seg hanging chain elongation vs analytical $\sum i m g / k$ | `< 2%` (10 sub), `< 0.5%` (20 sub) | `< 2%` (10 sub), `< 0.5%` (20 sub) |
| **S-2** | **Large-coordinate precision:** Pendulum at `1e6 m` matches world-origin velocity & edge length | `< 1e-10 m/s`, `< 1e-11 m` | `< 1e-4 m/s`, `< 1e-6 m` |
| **S-3** | **Tet inversion recovery:** Coupled 2×2 SNH & signed volume un-invert $-2\cdot 6V_0$ to $> 0.99\,V_0$ | `volRatio > 0.99`, zero NaN | `volRatio > 0.99`, zero NaN |
| **S-4** | **Rest-state & rigid-motion invariance:** Unloaded SNH cube (1 s) & rigid-rotated cloth | `maxDrift < 1e-14 m` | `maxDrift < 1e-6 m` |
| **S-5** | **Singularity-free dihedral bend:** Flat-angle FD accuracy + folded-quad symmetry & $|L|$ | `FD < 1e-7`, `sym < 1e-12`, `|L| < 1e-12` | `FD < 1e-3`, `sym < 1e-6`, `|L| < 1e-5` |
| **S-6** | **Two-way rigid–soft coupling & ramp friction:** Single off-center impulse + $20^\circ$ ramp | `|dP| < 1e-14`, `|dL| < 1e-14`; $\mu=0.5$ `< 0.01 m`, $\mu=0.2$ `> 1.0 m` | `|dP| < 1e-5`, `|dL| < 1e-5`; $\mu=0.5$ `< 0.01 m`, $\mu=0.2$ `> 1.0 m` |
| **S-7** | **Self-collision spatial hash exactness:** Folded 3D cloth pairs vs $O(N^2)$ brute-force | 100% exact pair match & canonical order | 100% exact pair match & canonical order |
| **S-8** | **Force fields:** Conservative `Yoshida4` 100 s energy, quad-drag terminal vel, buoyancy eq. | `dE < 1e-5`, `drag < 1e-8`, `buoy < 1e-8 m` | `dE < 2e-2`, `drag < 1e-4`, `buoy < 1e-4 m` |
| **S-9** | **Bitwise determinism:** `StateHasher` FNV-1a digest across repeated runs & Debug/Release | Exact 64-bit match | Exact 64-bit match |

---

## 6. Cartograph Registry Audit & Cycle 19 Extraction Plan

- **Departments checked (`.cartograph/departments/`):** Only `woodworking` exists; no physics/simulation department.
- **Widgets reused directly in Build Slice 5 (`.cartograph/library/universal/`):**
  - `universal-dynamic-bvh3d-nim` (via `collision/broadphase.nim`) — soft–rigid broadphase.
  - `universal-gjk-epa3d-nim` (via `collision/gjk_epa.nim`) — `skConvexHull` vertex–shape narrowphase fallback.
  - `universal-fp-state-hash-nim` (via `determinism.nim`) — bitwise determinism verification (`S-9`).
  - `universal-symplectic-integrators-nim` (via `integrators.nim`) — conservative force field integration (`S-8`).
  - `universal-quat3d-nim`, `universal-aabb3d-nim` (via Layer 0 math).
- **New widgets to scaffold, validate, and check in during Cycle 19 (`cartograph create` → `validate` → `checkin`):**
  1. `universal-spatial-hash3d-nim` — generic `T: SomeFloat` deterministic prefix-sum 3D spatial hash grid with timestamp deduplication (zero `Table` allocations, pure `std/`).
  2. `universal-snh-xpbd-nim` — generic `T: SomeFloat` Coupled 2×2 Block Stable Neo-Hookean XPBD tet constraint solver + Kuhn 5-tet mesh builder.
  3. `universal-cloth-bending-nim` — generic `T: SomeFloat` singularity-free signed-`atan2` dihedral + cotangent isometric cloth bending constraints.

---

## 7. References
- Bridson, R., Marino, S. & Fedkiw, R. (2003). *Simulation of Clothing with Folds and Wrinkles*. Eurographics/SIGGRAPH SCA '03.
- Tamstorf, R. & Grinspun, E. (2013). *Discrete Bending Forces and Their Jacobians*. Graphical Models, 75(6), 362–370.
- Macklin, M. & Müller, M. (2021). *A Constraint-based Formulation of Stable Neo-Hookean Materials*. ACM SIGGRAPH MIG '21.
- Müller, M., Macklin, M., Chentanez, N., Jeschke, S. & Kim, T.-Y. (2020). *Detailed Rigid Body Simulation with Extended Position Based Dynamics*. SCA '20.
- Yoshida, H. (1990). *Construction of higher order symplectic integrators*. Physics Letters A, 150(5–7), 262–268.
