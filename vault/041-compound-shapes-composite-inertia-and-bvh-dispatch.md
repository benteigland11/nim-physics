# 041 — Compound Shapes, Composite Inertia Diagonalization & BVH Child Dispatch (Slice 11, Slot 0)

**Cycle:** 40 (Slot 0 — Research & Synthesis)  
**Date:** 2026-12-18  
**Question:** Evaluate **Compound Shapes & Multi-Shape Bodies (`ckCompound`)** vs **Reduced-Coordinate Articulations (Featherstone ABA)** for Build Slice 11, and design the composite mass-property, principal-axis diagonalization, internal BVH child-dispatch, and multi-manifold narrowphase architecture for `nim-physics`.

---

## 1. Slice 11 Prioritization: Compound Shapes vs Featherstone ABA

| Dimension | Compound Shapes (`ckCompound`) | Reduced-Coordinate Articulations (Featherstone ABA) |
|---|---|---|
| **Scope unlocked** | Arbitrary non-convex dynamic & static rigid bodies (L-brackets, tables, chairs, vehicles, spacecraft, rigid robot links) across the **entire** existing engine | Tree-topology zero-stretch joint chains & high-mass-ratio robotic manipulators |
| **Integration with `TGS_Soft`** | Zero hot-solver changes: principal-axis re-centering keeps `BodySim.invInertiaBody: Vec3[T]` diagonal and `BodyState` untouched | Orthogonal generalized-coordinate integrator; requires operational-space impulse coupling ($J M^{-1} J^T$) with `TGS_Soft` contacts |
| **Dependency order** | Prerequisite for realistic articulated links (robot arms & legs are multi-convex compounds) | Benefits directly from `ckCompound` once built |
| **Parallel / Determinism risk** | Reuses existing `WorldScratch` multi-manifold pipeline + `makePairKey` + `stepParallel` | Requires new per-articulation parallel scheduling & contact-coupling passes |

**Decision:** Target **Compound Shapes & Exact Composite Mass Properties (`ckCompound`)** for **Build Slice 11** (Cycles 40–43), and defer Featherstone ABA to Slice 12+.

---

## 2. Exact Composite Mass Properties & Principal-Axis Re-Centering

### 2.1 Reference Engines
- **Jolt Physics (`StaticCompoundShape` / `MutableCompoundShape`)** [Rouwe, *JoltPhysics Architecture.md*]: Computes total mass, combined center of mass (COM), and inertia tensor via Steiner's parallel-axis theorem; shifts all child transforms into the COM frame so the body's origin is always its COM, and diagonalizes the symmetric $3\times 3$ inertia tensor into principal axes so the solver stores only a diagonal inverse inertia vector.
- **Rapier / Parry (`Compound`, `MassProperties::from_compound`)** [Dimforge, `parry3d/mass_properties/mass_properties_compound.rs`]: Combines per-child `MassProperties` (local COM, mass, rotated local inertia + parallel-axis shift), computes the principal inertia frame via symmetric $3\times 3$ eigendecomposition, and stores `local_com` + `principal_inertia_local_frame`.

### 2.2 Exact Primitive Inertia Audit of `arena.nim`
Inspecting `src/nim_physics/dynamics/arena.nim` (`computeBodyInvInertia`, lines 135–160) uncovered two accuracy gaps that compound shapes expose immediately:
1. **`skCapsule` currently uses an unnormalized approximation** (`iy = 0.5*m*r^2`, `ixz = m*(1/12 h^2 + 0.25 r^2) + 0.4 m r^2`), which omits the cylinder-vs-hemisphere volume weighting and the hemisphere parallel-axis shift. For a solid capsule of radius $r$ and cylinder half-height $h$ ($H = 2h$):
   $$V_{\text{cyl}} = 2\pi r^2 h, \quad V_{\text{sph}} = \frac{4}{3}\pi r^3, \quad m_c = m\frac{V_{\text{cyl}}}{V_{\text{cyl}}+V_{\text{sph}}}, \quad m_s = m - m_c$$
   $$I_y = \frac{1}{2} m_c r^2 + \frac{2}{5} m_s r^2, \qquad I_{xz} = m_c\left(\frac{1}{12}H^2 + \frac{1}{4}r^2\right) + m_s\left(\frac{2}{5}r^2 + h^2 + \frac{3}{4}hr\right)$$
   (Exact in both limits: $h \to 0 \Rightarrow \frac{2}{5}mr^2$ sphere; $r \to 0 \Rightarrow \frac{1}{12}mH^2$ rod.)
2. **`skConvexHull` currently uses a bounding cube of `maxExtent`**, which overestimates inertia by $2\times$–$8\times$ for slender or asymmetric hulls. Slot 1 will evaluate exact tetrahedral integration [Kallay 2006, *JGT* 11(2); Tonon 2004] vs tight AABB fallback for hulls without face topology.

### 2.3 Steiner Parallel-Axis Theorem & Principal-Axis Frame
Given $N$ children with masses $m_i > 0$, local transforms $(p_i, R_i)$, child COMs $c_i$ (in child local frame; $0$ for sphere/box/capsule), and child COM-frame inertia tensors $I_i$:
1. Total mass and composite COM:
   $$M = \sum_{i=1}^N m_i, \qquad c = \frac{1}{M} \sum_{i=1}^N m_i (p_i + R_i c_i)$$
2. Composite inertia tensor about $c$ (in unshifted compound frame):
   $$I_{\text{comp}} = \sum_{i=1}^N \Big( R_i I_i R_i^T + m_i\big(\|d_i\|^2 I_3 - d_i d_i^T\big) \Big), \qquad d_i = p_i + R_i c_i - c$$
3. Symmetric $3\times 3$ eigendecomposition $I_{\text{comp}} = V \,\mathrm{diag}(\lambda_x, \lambda_y, \lambda_z)\, V^T$ with $V \in SO(3)$ ($\det(V) = +1$, $V^T V = I_3$).
4. **Principal-axis re-centering (zero solver overhead):**
   - Let $q_p = \mathrm{quat}(V)$ and $T_{\text{body}} = (c, q_p)$ be the compound's mass-center principal frame relative to the user's authoring frame.
   - Each child's stored local transform inside `CompoundShape[T]` is baked into the principal COM frame:
     $$p_i' = V^T (p_i - c), \qquad q_i' = q_p^{-1} q_i$$
   - The body stores `invInertiaBody = (1/lambda_x, 1/lambda_y, 1/lambda_z)` (already diagonal!), and `createCompoundBody` shifts the user's initial world transform $(p_w, q_w)$ by $T_{\text{body}}$ (returning `comOffset` & `principalRot` on the built `CompoundShape[T]` so rendering/joint anchors can convert between authoring frame and body COM frame cleanly).

### 2.4 Cyclic Jacobi vs Analytical Cardano for $3\times 3$ Symmetric Eigensolver
Analytical Cardano trigonometric formulas [Kopp 2008, *Int. J. Mod. Phys. C* 19(3), arXiv:physics/0610206; Eberly 2014, *A Robust Eigensolver for 3×3 Symmetric Matrices*] are fast but require careful cross-product fallback branches to avoid losing eigenvector orthogonality when two eigenvalues are nearly equal (isotropic spheres/cubes, dumbbells, symmetric tables).

Cyclic Jacobi with exact $2\times 2$ Givens rotations [Golub & Van Loan, §8.5.2] preserves $V \in SO(3)$ by construction (every step multiplies by a pure Givens rotation $G_{pq}(\theta)$), handles repeated/degenerate eigenvalues without special cases, and requires zero heap allocations.

#### Empirical Nim 2.4.4 Benchmark (`-d:release --mm:arc`, 10,000 random + pathological matrices)
Tested across 5 equal strata: isotropic $(1,1,1)$, axially symmetric $(2.5, 2.5, 0.1)$, extreme anisotropy $(10^{-2}, 10^2, 10^4)$, near-degenerate $(1, 1+10^{-5}, 1+2\cdot 10^{-5})$, and random $[0.05, 50]^3$ rotated by uniform random unit quaternions:

| Precision | $N$ | Max Recon $\frac{\|V\Lambda V^T - A\|_F}{\|A\|_F}$ | Max Ortho $\|V^T V - I\|_F$ | $\min \det(V)$ | Avg Sweeps | Max Sweeps | Time / Call |
|---|---:|---:|---:|---:|---:|---:|---:|
| `float32` | 10,000 | `6.248e-07` | `9.805e-07` | `0.999999` | 4.32 | 16 | **229.4 ns** |
| `float64` | 10,000 | `1.486e-15` | `2.159e-15` | `1.000000` | 3.15 | 16 | **322.1 ns** |

*Note for Slot 1:* A small fraction of matrices hit `maxSweeps = 16` because the prototype used a global `tol = eps * scale` threshold while the $10^6$-anisotropy stratum has tiny off-diagonals near `1e-7 * scale` that oscillate by 1 ULP; switching to Golub–Van Loan's per-entry convergence test `abs(apq) <= eps * (abs(app) + abs(aqq))` (or `sqrt(eps)` stopping criterion for the final ULP) should eliminate the 16-sweep tail.

#### Empirical Steiner Parallel-Axis Verification (Nim 2.4.4, `-d:release --mm:arc`)
- **8-octant solid box invariance** ($2\times 4\times 6$ solid box, $m=8$, split into 8 identical $1\times 2\times 3$ sub-boxes, $m=1$ each):
  - `float32`: relative Frobenius error **`4.664e-08`**
  - `float64`: relative Frobenius error **`8.687e-17`**
- **Asymmetric L-bracket** (box1 $m=2, h=(1, 0.2, 0.2)$ at $(0,0,0)$ + box2 $m=1, h=(0.2, 0.8, 0.2)$ at $(0.8, 0.8, 0)$):
  - Composite COM = `(0.2667, 0.2667, 0.0000)`, off-diagonal $I_{xy} = -0.4267$, principal moments = `(0.4466, 1.4067, 1.7733)`
  - Eigendecomposition reconstruction residual: **`3.654e-08`** (`f32`) / **`1.076e-16`** (`f64`).

---

## 3. Shape Storage & Linear-vs-BVH Child Dispatch Crossover

### 3.1 Storage Layout
Mirroring `staticMeshes: seq[StaticTriMesh[T]]` and `heightFields: seq[HeightField[T]]` in `PhysicsWorld[T]`:
- Add `ckCompound` to `ColliderKind` in `arena.nim`.
- Store `compounds*: seq[CompoundShape[T]]` on `PhysicsWorld[T]`, indexed by `sim.staticColliderIdx` (renamed or aliased cleanly to `colliderIdx: int32` while keeping backward compatibility).
- Keeping `CompoundShape[T]` out of `ConvexShape[T]` ensures `ConvexShape[T]` remains non-recursive, stack-friendly, and zero-overhead for all single-shape bodies.
- Each `CompoundChild[T]` stores:
  - `shape*: ConvexShape[T]`
  - `localTransform*: Transform[T]` (baked into the compound's principal COM frame)
  - `localAabb*: Aabb[T]` (precomputed in compound principal COM frame for fast child-AABB culling)
  - `mass*: T` (or density-derived mass)
  - `userData*: uint32` (optional child tag / sub-shape ID)

### 3.2 Empirical Linear Scan vs Flat BVH Crossover (Nim 2.4.4, `f32`, `-d:release --mm:arc`, 100k queries)
Benchmarking child-AABB overlap queries against random child assemblies ($N \in [2, 128]$, child radius $0.2$–$0.6$ in $[-5, 5]^3$, query half-extent $0.4$, flat binary BVH with `leafCapacity = 2`):

| Children $N$ | Linear Scan | Flat BVH | BVH Speedup |
|---:|---:|---:|---:|
| 2 | 3.9 ns | 2.3 ns | 1.68× (root cull) |
| 4 | **7.0 ns** | 7.7 ns | 0.91× (linear wins) |
| 8 | 19.0 ns | **7.6 ns** | **2.51×** |
| 12 | 32.9 ns | **15.5 ns** | **2.13×** |
| 16 | 63.8 ns | **16.3 ns** | **3.91×** |
| 24 | 85.5 ns | **20.9 ns** | **4.09×** |
| 32 | 114.8 ns | **26.0 ns** | **4.41×** |
| 64 | 322.0 ns | **43.4 ns** | **7.42×** |
| 128 | 668.9 ns | **91.4 ns** | **7.32×** |

**Crossover Rule:**
- Always test the compound's root `localBounds: Aabb[T]` first.
- For **$N \le 4$** children: direct linear scan over `children[i].localAabb` (zero BVH build cost or node memory; $\le 7\text{ ns}$).
- For **$N > 4$** children: build a flat binned-SAH binary BVH (`leafCapacity = 2`, 32B `f32` / 56B `f64` nodes) over `children[i].localAabb`.

---

## 4. Multi-Manifold Narrowphase, Contact-Cache Keying & Queries

`PhysicsWorld` already supports multi-manifold narrowphase per body pair via:
- `outManifolds: var array[MaxTerrainManifolds, ContactManifold[T]]` (currently `MaxTerrainManifolds = 4`, rename/alias to `MaxPairManifolds`)
- `makePairKey(ia, ib, uint8(clusterIdx))` (8-bit cluster index in `ContactCache`, preserving strict lexicographic order for deterministic sorted-merge warm starting).

For `ckCompound` narrowphase:
1. **`Compound vs Convex`**: Transform the convex shape's world AABB into the compound's local frame (with `pairSpec` inflation), collect candidate children via linear scan ($N \le 4$) or flat BVH ($N > 4$), run `collideWithSpeculative` on each candidate child, mix `childIdx` into each contact point's `featureId: uint64` (so warm-starting matches each child's contacts uniquely!), and cluster raw contacts into $\le 4$ normal-cone manifolds via `clusterContactsByNormalInto` from `cg/universal_contact_manifold3d_nim`.
2. **`Compound vs Compound`**: Dual-tree / outer-child-vs-inner-BVH overlap traversal (to be benchmarked in Slot 1), running `collideWithSpeculative` on overlapping child pairs, mixing `(childA, childB)` into `featureId`, and clustering into $\le 4$ manifolds.
3. **`Compound vs TriMesh / HeightField`**: Iterate compound children whose world AABB overlaps the terrain bounds, dispatch existing `collideConvexVsTriMesh` / `collideConvexVsHeightField`, and merge/cluster into $\le 4$ manifolds.
4. **Broadphase AABB**: For `ckCompound`, compute world AABB via exact `transformed(compound.bounds, xf)` (O(1)) or tighter per-child union when $N \le 4$ (Slot 1 will measure tightness vs cost for thin rotated L-brackets!).
5. **Scene Queries (`raycast`, `sweepShape`, `overlapShape`)**: Transform ray/sweep into compound local frame, traverse linear/BVH children, and return closest hit with `subShapeIdx: int32` (or `-1` for single-shape bodies).

---

## 5. Cartograph Registry & Library Audit

Searched `.cartograph/departments/` (only `woodworking` exists; no physics/math department) and all 24 `universal-*-nim` widgets in `.cartograph/library/universal/`:
- **Direct reuse candidates for Build Slice 11:**
  - `universal-contact-manifold3d-nim` v1.1.0 (installed in `cg/`): reuse `clusterContactsByNormalInto` and `reduceManifold4` for multi-child contact clustering without duplicating reduction logic.
  - `universal-aabb3d-nim` v1.0.0 & `universal-quat3d-nim` v1.0.0 (installed in `cg/`): core 3D AABB & quaternion primitives.
  - `universal-static-bvh3d-nim` v1.0.0 (installed in `cg/`): reference flat binned-SAH BVH architecture (note: currently specialized to `StaticTriMesh` triangles; Slot 1 will evaluate whether to generalize its AABB-BVH core or keep a lean generic AABB-BVH for compound children).
- **No existing widget** provides a generic 3×3 symmetric eigensolver or Steiner parallel-axis composite inertia calculator.
- **Proposed Slice 11 extraction candidate:** `universal-sym-eigen3x3-nim` (or `universal-inertia3d-nim`) — pure-Nim generic `T: SomeFloat` cyclic Jacobi $3\times 3$ symmetric eigensolver ($SO(3)$ guaranteed) + Steiner parallel-axis composite inertia & principal-axis re-centering, with full `f32`/`f64` invariants.

---

## 6. Open Questions for Cycle 41 (Slot 1)
1. **Compound-vs-Compound & Multi-Leg Stability:** Does normal-cone clustering (4-point max-area reduction per normal cone) stabilize a 4-legged table, an 8-legged spider, and an L-bracket hitting floor + wall simultaneously, or do we need a higher `MaxPairManifolds` (e.g. 4 vs 8) or per-child-pair warm-start preservation? Prototype in Nim 2.4.4 with actual `TGS_Soft`!
2. **Jacobi Convergence Tail & Exact Polyhedral Inertia:** Verify Golub–Van Loan per-entry stopping criteria to eliminate the 16-sweep tail on $10^6$-anisotropy matrices, and benchmark Kallay (2006) exact tetrahedral inertia for `skConvexHull` (when faces are available) vs tight bounding-box fallback.
3. **Broadphase AABB Tightness:** Compare O(1) `transformed(compound.bounds, xf)` vs union of `transformed(child.localAabb, childWorldXf)` for rotated L-brackets/crosses.
4. **Exact-Momentum Anisotropic Rotation (`gmSplitting`):** Check whether fixing `world.nim` `integrateBodyForces` (which currently discards the updated `qt` from `freeRigidSplitStep`) belongs in Slice 11 as a small companion fix or stays separate.
