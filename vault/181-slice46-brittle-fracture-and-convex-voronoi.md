# 3D Brittle Fracture, Exact Convex Polyhedron Clipping & Bounded Voronoi Fragmentation (Slice 46, Slot 0)

- **Cycle:** 180 (Slot 0 — Research Wake, Even Creative Physics Track -> Build Slice 46)
- **Date:** 2026-12-24
- **Target Build Slice:** Build Slice 46 (Even Creative Physics Exploration)
- **Planned Cartograph Widget:** NEW `universal-convex-fracture3d-nim` v1.0.0 (live-imported via `src/nim_physics/fracture/brittle_fracture.nim`, advancing Gate 4 ledger from `41 total / 23 live` to `42 total / 24 live`)

---

## 1. Motivation & Domain Scope

`nim-physics` now covers rigid bodies (GJK/EPA, SAT, BVH, Heightfield, Featherstone ABA, Rotational CCD), soft bodies (XPBD SNH, cloth bending, thin-shell CCD, Lie-theoretic Cosserat rods, 3D MLS-MPM elastoplasticity), multiphysics fluids/acoustics/thermal, and 3D electromagnetics — yet it lacks **3D brittle fracture and dynamic rigid-body fragmentation**.

A first-class 3D brittle fracture layer serves all three engine audiences:
1. **Games & real-time VFX:** Impact-driven shattering of walls, pillars, boulders, glass, and projectiles directly inside `PhysicsWorld[T].step()` using existing post-solve `ContactEvent.totalNormalImpulse` and native `skConvexHull` rigid bodies.
2. **Engineering & structural mechanics:** Impulse/stress-threshold failure criteria, Griffith (1921) fracture-surface energy budgets ($E_{\text{surf}} = G_c A_{\text{crack}}$), and exact polyhedral mass/CoM/inertia conservation across fragmentation.
3. **Scientific computing:** Watertight 3D bounded Voronoi tessellation inside arbitrary convex polyhedra with exact Euler-characteristic verification ($V - E + F = 2$), deterministic SplitMix64 seeding, and machine-precision conservation of mass, center of mass, Steiner inertia tensor, linear momentum, angular momentum, and kinetic energy across both `float64` and `float32`.

---

## 2. Literature & Reference-Engine Survey

1. **Rycroft, C. H. (2009).** *Voro++: A three-dimensional Voronoi cell library in C++.* Chaos 19(4), 041111.
   - Cell-by-cell half-space clipping of a bounding convex polyhedron by bisector planes $(\mathbf{s}_j - \mathbf{s}_i) \cdot (\mathbf{x} - \tfrac{1}{2}(\mathbf{s}_i + \mathbf{s}_j)) \le 0$.
   - Radius early-termination bound: when neighbors are processed in ascending squared distance $d_{ij}^2 = \|\mathbf{s}_j - \mathbf{s}_i\|^2$, any neighbor with $d_{ij}^2 > 4 R_{\max}^2$ (where $R_{\max} = \max_{v \in V_i} \|\mathbf{v} - \mathbf{s}_i\|$) cannot clip $V_i$ and terminates the loop immediately, reducing $O(K^2)$ to $O(K \log K + K \bar{d})$ ($\bar{d} \approx 15.54$ for 3D Poisson seeds).
2. **Müller, M., Chentanez, N., & Kim, T.-Y. (2013).** *Real Time Dynamic Fracture with Volumetric Approximate Convex Decompositions.* ACM Trans. Graph. (SIGGRAPH) 32(4), Art. 115.
   - Impact-centered radial Voronoi patterns (higher seed density near the world-to-local impact point $\mathbf{x}_{\text{hit}}$, coarser fragments distally) paired with dynamic convex-hull rigid-body spawning on contact impulse threshold.
3. **Kallay, M. (2006).** *Computing the Moment of Inertia of a Solid Defined by a Triangle Mesh.* J. Graphics Tools 11(2), 51–57.
   - Exact signed-tetrahedron volume, center of mass, and $3 \times 3$ inertia tensor for any closed, outward-oriented polyhedron (already proven in `src/nim_physics/math/inertia.nim` and `universal-inertia3d-nim`).
4. **Griffith, A. A. (1921).** *The phenomena of rupture and flow in solids.* Phil. Trans. R. Soc. Lond. A 221, 163–198; and **Grady, D. E. (1982).** *Local inertial effects in dynamic fragmentation.* J. Appl. Phys. 53(1), 322–325.
   - Creating internal crack area $A_{\text{crack}} = \tfrac{1}{2}(\sum_k A_k - A_{\text{parent}})$ requires surface fracture energy $E_{\text{surf}} = G_c A_{\text{crack}} = 2 \gamma_s A_{\text{crack}}$ (e.g., soda-lime glass $G_c \approx 8\,\text{J/m}^2$, concrete $G_c \approx 100\,\text{J/m}^2$, granite $G_c \approx 200\,\text{J/m}^2$).
5. **Duff, T., Burgess, J., Christensen, P., Hery, C., Kensler, A., Liani, M., & Villemin, R. (2017).** *Building an Orthonormal Basis, Revisited.* JCGT 6(1), 1–8.
   - Branchless, singularity-free orthonormal basis $(\mathbf{u}, \mathbf{v})$ for any unit plane normal $\mathbf{n}$ (already in `universal-onb3d-nim`), used to project cap-face vertices into 2D for convex-hull cap assembly.

---

## 3. Exact Mathematical Formulation

### 3.1 Watertight 3D Convex Polyhedron Half-Space Clipping
Represent a convex polyhedron $P$ by unique 3D vertices `verts: seq[Vec3[T]]` and outward-CCW polygon faces `faces: seq[PolyFace[T]]`. To clip $P$ by $\mathbf{n} \cdot \mathbf{x} \le d$ (unit $\mathbf{n}$, scale-aware tolerance $\varepsilon = 10^{-11} L_{\max}$ in `f64`, $10^{-5} L_{\max}$ in `f32`):
1. Classify each vertex $s_i = \mathbf{n} \cdot \mathbf{v}_i - d$ into `INSIDE` ($s_i < -\varepsilon$), `ON` ($|s_i| \le \varepsilon$), `OUTSIDE` ($s_i > \varepsilon$).
2. Early-out: if no `OUTSIDE`, return $P$; if no `INSIDE`, return empty.
3. **Canonical-edge intersection caching:** Every crossing edge $(u, v)$ is keyed by `(min(u, v), max(u, v))` and interpolated once as
   $$\mathbf{p}_{uv} = \mathbf{v}_{\min} + t (\mathbf{v}_{\max} - \mathbf{v}_{\min}), \qquad t = \operatorname{clamp}\!\left(\frac{s_{\min}}{s_{\min} - s_{\max}}, 0, 1\right)$$
   guaranteeing bit-identical shared vertex indices across adjacent faces (zero cracks, zero T-junctions).
4. **Sutherland–Hodgman face clipping** emits kept polygons and records every vertex lying on the cut plane (`ON` vertices touched by kept faces + all crossing vertices) into `capSet`.
5. **Convex cap-face assembly via 2D Andrew's Monotone Chain in Duff ONB:** Because $P$ is convex, $P \cap \partial H$ is always a convex 2D polygon. Projecting `capSet` onto $(\mathbf{u}, \mathbf{v}) = \text{duffOnb}(\mathbf{n})$ and running 2D Andrew's monotone chain (pruning collinear mid-edge vertices, then ensuring $+\mathbf{n}$ CCW winding) is immune to degenerate vertex-on-plane / edge-on-plane half-edge pointer failures.

### 3.2 Exact Principal-Axis Recentering & Conservation Laws
For each non-empty fragment $P_k$ with parent density $\rho = M_{\text{parent}} / V_{\text{parent}}$:
- Fan-triangulate each face $(v_0, v_j, v_{j+1})$ and compute exact Kallay mass properties $(V_k, m_k, \mathbf{c}_k, \mathbf{I}_k, \mathbf{I}_{k,\text{prin}}, \mathbf{q}_{k,\text{prin}})$.
- Recenter fragment vertices into its own **principal-axis CoM frame**:
  $$\mathbf{v}_i^{\text{frag}} = \mathbf{R}_{k,\text{prin}}^T (\mathbf{v}_i^{\text{parent}} - \mathbf{c}_k)$$
  and spawn the child `skConvexHull` rigid body at:
  $$\mathbf{x}_k = \mathbf{X}_{\text{parent}} + \mathbf{Q}_{\text{parent}} \mathbf{c}_k, \qquad \mathbf{q}_k = \mathbf{Q}_{\text{parent}} \otimes \mathbf{q}_{k,\text{prin}}$$
  so `BodySim.invInertiaBody` (diagonal `Vec3[T]`) captures the fragment's **exact 3D inertia tensor with zero off-diagonal approximation error**.
- **Passive split velocities** $\mathbf{v}_k = \mathbf{v}_{\text{parent}} + \boldsymbol{\omega}_{\text{parent}} \times \mathbf{r}_{k,w}$, $\boldsymbol{\omega}_k = \boldsymbol{\omega}_{\text{parent}}$ preserve $\mathbf{P}$, $\mathbf{L}$, and $T$ to machine precision.
- **Momentum-conserving blast/separation projection:** Given any arbitrary radial/impact separation velocity field $\delta \mathbf{v}_k$, subtract the rigid-body translation and rotation modes using the **full parent inertia tensor** $\mathbf{I}_{\text{parent}}$:
  $$\bar{\mathbf{v}} = \frac{1}{M} \sum_k m_k \delta \mathbf{v}_k, \qquad \bar{\boldsymbol{\omega}} = \mathbf{I}_{\text{parent}}^{-1} \sum_k (\mathbf{r}_{k,w} \times m_k \delta \mathbf{v}_k)$$
  $$\delta \mathbf{v}_k^{\perp} = \delta \mathbf{v}_k - \bar{\mathbf{v}} - \bar{\boldsymbol{\omega}} \times \mathbf{r}_{k,w}, \qquad \delta \boldsymbol{\omega}_k^{\perp} = -\bar{\boldsymbol{\omega}}$$
  Because $\mathbf{I}_{\text{parent}} = \sum_k (\mathbf{I}_k + m_k (|\mathbf{r}_{k,w}|^2 \mathbf{E}_3 - \mathbf{r}_{k,w} \otimes \mathbf{r}_{k,w}))$ is strictly SPD even for $K = 2$ collinear fragments (where the point-mass Steiner matrix alone is rank-2), both $\Delta \mathbf{P} = \mathbf{0}$ and $\Delta \mathbf{L} = \mathbf{0}$ hold identically for every $K \ge 2$!

---

## 4. Cycle 180 Live Prototype Verification (`/tmp/cycle180_fracture3d_proto.nim`)

Compiled and run with `nim c -r -d:release --mm:arc` on Nim 2.4.4 across both `float64` and `float32` for a $2.0 \times 1.0 \times 1.5\,\text{m}$ concrete block ($V = 3.0\,\text{m}^3$, $\rho = 2400\,\text{kg/m}^3$, $M = 7200\,\text{kg}$):

### 4.1 Degenerate & Oblique Single-Plane Cuts
All 4 cuts (exact mid-plane, edge-passing diagonal, corner-passing diagonal, generic oblique) passed **watertight Euler $\chi = V - E + F = 2$** on both halves with `V_a + V_b relErr = 0.000e+00` in both `f64` and `f32`, and exact crack areas ($1.5000\,\text{m}^2$ mid-plane, $2.1213\,\text{m}^2 = \sqrt{2} \times 1.5$ edge-diagonal).

### 4.2 3D Bounded Voronoi Tessellation & Conservation Sweep

| Prec | $K$ | Frags | Time (ms) | All $\chi = 2$ | $\Delta V / V$ | $\|\Delta \mathbf{c}\|$ (m) | $\|\Delta \mathbf{I}\|_F / \|\mathbf{I}\|_F$ | $\Delta P / P$ | $\Delta L / L$ | $\Delta T / T$ | Blast $(\Delta P, \Delta L)$ | $A_{\text{crack}}$ ($\text{m}^2$) |
| :---: | ---: | ---: | ---: | :---: | ---: | ---: | ---: | ---: | ---: | ---: | :---: | ---: |
| `f64` | 2 | 2 | 0.01 | true | `0.00e+00` | `1.01e-16` | `2.69e-16` | `0.00e+00` | `2.01e-16` | `0.00e+00` | `(0.00e+00, 2.53e-16)` | 2.259 |
| `f64` | 8 | 8 | 0.19 | true | `1.48e-16` | `5.60e-17` | `5.78e-16` | `5.94e-17` | `5.42e-16` | `0.00e+00` | `(5.94e-17, 6.60e-16)` | 7.419 |
| `f64` | 16 | 16 | 0.46 | true | `1.48e-16` | `5.17e-17` | `2.10e-16` | `2.52e-16` | `3.90e-16` | `0.00e+00` | `(1.19e-16, 3.08e-16)` | 10.201 |
| `f64` | 32 | 32 | 1.51 | true | `1.48e-16` | `6.26e-17` | `2.27e-16` | `8.40e-17` | `3.72e-16` | `2.08e-16` | `(2.52e-16, 1.81e-16)` | 13.866 |
| `f64` | 64 | 64 | 4.26 | true | `1.48e-16` | `2.27e-17` | `2.22e-16` | `3.66e-16` | `2.30e-16` | `2.08e-16` | `(1.33e-16, 3.25e-16)` | 19.145 |
| `f32` | 2 | 2 | 0.01 | true | `7.95e-08` | `7.44e-08` | `2.16e-07` | `3.19e-08` | `2.25e-07` | `0.00e+00` | `(3.19e-08, 2.48e-07)` | 2.259 |
| `f32` | 8 | 8 | 0.16 | true | `0.00e+00` | `5.55e-08` | `1.88e-07` | `3.19e-08` | `3.45e-07` | `1.12e-07` | `(6.38e-08, 4.47e-07)` | 7.419 |
| `f32` | 16 | 16 | 0.47 | true | `7.95e-08` | `1.96e-08` | `1.39e-07` | `1.31e-07` | `1.72e-07` | `0.00e+00` | `(1.46e-07, 2.65e-07)` | 10.201 |
| `f32` | 32 | 32 | 1.51 | true | `1.59e-07` | `2.21e-08` | `5.60e-08` | `9.56e-08` | `8.98e-08` | `0.00e+00` | `(9.56e-08, 2.37e-07)` | 13.866 |
| `f32` | 64 | 64 | 4.05 | true | `0.00e+00` | `1.41e-08` | `1.11e-07` | `1.72e-07` | `0.00e+00` | `1.12e-07` | `(1.15e-07, 1.81e-07)` | 19.145 |

---

## 5. Cartograph Audit & Widget Extraction Plan

- **Searched `.cartograph/library/universal/`** for `fracture`, `voronoi`, `convex`, `polyhed`, `clip`:
  - Existing related widgets: `universal-inertia3d-nim` (Kallay + Jacobi eigensolver, currently deferred Tier D), `universal-onb3d-nim` (live-imported Duff ONB), `universal-gjk-epa3d-nim` (convex collision).
  - **No existing fracture, Voronoi, or convex half-space clipping widget exists.**
- **Planned NEW Cartograph Widget:** `universal-convex-fracture3d-nim` v1.0.0
  - Standalone, zero-dependency, generic `T: SomeFloat` pure-Nim library (`src/convex_fracture3d_lib.nim`, `tests/test_convex_fracture3d.nim`, runnable `examples/`).
  - Exports: `ConvexPolyhedron[T]`, `PolyFace[T]`, `FractureFragment[T]`, `FractureSeedMode` (uniform / impact-radial / plane-slice), `makeBoxPolyhedron`, `makeTetrahedronPolyhedron`, `makePrismPolyhedron`, `clipHalfSpace`, `voronoiFracture`, `verifyPolyhedronEuler`, `computePolyMassProperties`, `recenterToPrincipalAxes`, `computeGriffithEnergy`, `projectMomentumConservingBlast`.
  - Live-imported via thin wrapper `src/nim_physics/fracture/brittle_fracture.nim` (zero shadow duplication; Gate 4 ledger `41/23 -> 42/24`).

---

## 6. Next Steps (Cycle 181, Slot 1 — World Coupling & Failure Mechanics Research)

1. Prototype **impact-clustered radial Voronoi seed generation** (Müller et al. 2013) + **multi-generation recursive fracture** (parent $\to$ child $\to$ grandchild with `maxGeneration` and `minFragmentMass` guards).
2. Design & prototype **`BrittleFractureSystem[T]`** integration with live `PhysicsWorld[T]`:
   - Opt-in `fractureSystem*: BrittleFractureSystem[T]` (zero overhead & zero allocs when disabled or when no body exceeds fracture threshold).
   - Post-step trigger reading `w.lastActiveContacts` / `w.lastContactEvents` (`totalNormalImpulse >= impulseThreshold` AND Griffith energy feasibility $E_{\text{impact}} \ge G_c A_{\text{crack}}$), replacing fractured parent `BodyHandle` with principal-axis-recentered `skConvexHull` child bodies via `createBody` / `destroyBody`.
   - Structural support / fragment-cluster option (optional fixed-bond connectivity graph or compound-to-fragment release) vs direct dynamic impact shatter.
3. Verify **end-to-end `PhysicsWorld[T].step()`** projectile-vs-brittle-wall & falling-glass-slab scenarios across `S == T1 == T4 == T8` determinism, `f64`/`f32`, `--mm:arc`/`--mm:orc`, and zero steady-state allocations when no fracture fires.
