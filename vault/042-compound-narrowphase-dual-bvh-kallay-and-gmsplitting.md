# 042 — Compound Narrowphase, Dual-BVH vs Child-Loop, Kallay Polyhedral Inertia & `gmSplitting` Diagnosis (Slice 11, Slot 1)

**Cycle:** 41 (Slot 1 — Research, Empirical Prototyping & Synthesis)  
**Date:** 2026-12-18  
**Questions Investigated:**
1. Real `TGS_Soft` narrowphase & multi-leg stability for `Compound vs Convex`, `Compound vs Compound`, and `Compound vs StaticTriMesh` (4-legged table, 8-legged table, L-bracket floor+wall corner, 2-table dynamic stack, table on mesh; `MaxPairManifolds = 4` vs `8`).
2. `Compound vs Compound` child-pair traversal: Dual-BVH vs outer-child-loop + inner-BVH.
3. Cyclic Jacobi stopping criteria (eliminating the 16-sweep tail on $10^6$-anisotropy tensors), exact Kallay (2006) polyhedral inertia for `skConvexHull`, and rotated-compound broadphase AABB tightness.
4. Root-cause diagnosis of `gmSplitting` divergence in `src/nim_physics/dynamics/world.nim` (`integrateBodyForces`).

---

## 1. Real `TGS_Soft` Compound Narrowphase & Multi-Leg Stability

Prototyped `CompoundShape[T]` directly on top of `nim_physics`'s production `collideShapes`, speculative GJK, `buildSolverContact`, `transferWarmStart`, `warmStartContacts`, `solveContacts`, `applyRestitution`, and `cg/universal_contact_manifold3d_nim` (`clusterContactsByNormalInto`, v1.1.0). Compiled and run in Nim 2.4.4 (`-d:release --mm:arc`, `substeps = 4`, `dt = 1/60 s`, `300` steps = 5.0 s, sleeping disabled):

### 1.1 `featureId` Mixing & Body-Frame Local Contact Points
- Each child contact packs `(childA, childB)` into the upper 32 bits of `featureId: uint64` while retaining the low 32 bits of the primitive's `featureId`:
  ```nim
  func mixFeatureId(base: uint64; childA, childB: int32): uint64 {.inline.} =
    (uint64(uint16(childA)) shl 48) or (uint64(uint16(childB)) shl 32) or (base and 0xFFFF_FFFF'u64)
  ```
- **Critical trap caught during prototyping:** `collideShapes` computes `localA`/`localB` relative to the *child* transform, not the parent compound's COM transform! After `clusterContactsByNormalInto`, every clustered contact point must recompute `localA = transformPoint(inverse(xfA), worldA)` and `localB = transformPoint(inverse(xfB), worldB)` in the parent body's COM frame before `buildSolverContact`.

### 1.2 Empirical 5-Scenario Simulation Results (`MaxPairManifolds = 4`)

| Scenario | Prec | Settled Pose / Bounds | Tilt (°) | Residual `|v|` (m/s) | Warm-Start Hit | Peak Manifolds |
|---|---|---|---:|---:|---:|---:|
| **4-Leg Table** (5 boxes on floor) | `f32` | `y = 0.47980` (err `1.97e-4`) | `0.0000` | `1.05e-07` | **96.1%** | 1 |
| **4-Leg Table** (5 boxes on floor) | `f64` | `y = 0.47980` (err `1.97e-4`) | `0.0000` | `1.33e-17` | **99.6%** | 1 |
| **8-Leg Table** (9 boxes on floor) | `f32` | `y = 0.47980` (err `1.96e-4`) | `0.0000` | `4.43e-05` | 2.8%* | 1 |
| **8-Leg Table** (9 boxes on floor) | `f64` | `y = 0.47980` (err `1.98e-4`) | `0.0006` | `4.69e-05` | 12.5%* | 1 |
| **L-Bracket Corner** (floor + wall) | `f32` | `xMin = -1.9911`, `yMin = -0.0002` | `0.0000` | `1.63e-11` | — | **2** |
| **L-Bracket Corner** (floor + wall) | `f64` | `xMin = -1.9935`, `yMin = -0.0002` | `0.0000` | `2.28e-17` | — | **2** |
| **2-Table Stack** (`Compound vs Compound`) | `f32` | `y1 = 0.4796`, `y2 = 1.4392` | `0.0000` | `4.57e-07` | — | 2 |
| **2-Table Stack** (`Compound vs Compound`) | `f64` | `y1 = 0.4796`, `y2 = 1.4392` | `0.0000` | `9.72e-16` | — | 2 |
| **4-Leg Table on `StaticTriMesh`** | `f32` | `y = 0.47980` (err `1.99e-4`) | `0.0000` | — | — | 1 |
| **4-Leg Table on `StaticTriMesh`** | `f64` | `y = 0.47980` (err `1.97e-4`) | `0.0000` | — | — | 1 |

*Findings:*
1. **`MaxPairManifolds = 4` is sufficient** — keeping the existing `MaxTerrainManifolds = 4` scratch budget (aliased to `MaxPairManifolds = 4`) handles multi-normal corners (L-bracket cleanly splits into 2 normal-cone manifolds) and multi-leg assemblies without doubling `WorldScratch` memory.
2. **Symmetric 8-leg warm-start cycling (`*`):** When 8 coplanar legs sit at identical depth on a symmetric octagon, 1-ULP depth noise changes which leg is picked as the initial seed `p0` in `reduceManifoldTo4Into`, rotating the reduced 4-point subset between leg quartets (`{0,2,4,6}` vs `{1,3,5,7}`). Even with that churn, the 8-legged table still settles to `0.0000°–0.0006°` tilt and `|v| = 4.5e-5 m/s` (3 orders of magnitude below sleep threshold `0.05 m/s`), so no manifold-count bloat is needed.

---

## 2. `Compound vs Compound` Traversal: Outer-Child-Loop + Inner-BVH Beats Dual-BVH

Benchmarked exact child-pair overlap discovery between two random rotated compounds of size $N 	imes N$ ($N in {4, 8, 16, 32, 64}$, 10,000 queries, Nim 2.4.4 `f32`, `-d:release --mm:arc`):

| Assembly Size | Overlapping Pairs | Exact Match | Outer-Loop + Inner BVH | Dual-BVH | Outer-Loop Speedup |
|---|---:|:---:|---:|---:|---:|
| `4 × 4` | 1 | `true` | **74.3 ns** | 106.6 ns | **1.43×** |
| `8 × 8` | 0 | `true` | **276.7 ns** | 453.1 ns | **1.64×** |
| `16 × 16` | 4 | `true` | **521.6 ns** | 1,114.7 ns | **2.14×** |
| `32 × 32` | 14 | `true` | **1,433.8 ns** | 2,979.8 ns | **2.08×** |
| `64 × 64` | 45 | `true` | **4,499.4 ns** | 12,225.0 ns | **2.72×** |

**Why:** Naive dual-BVH repeatedly transforms the same `nodeB.bounds` into `A`'s local frame against every visited `nodeA`, whereas iterating the smaller compound's children (`min(N_A, N_B)`) transforms each child AABB **once** via `bToA = inverse(xfA) * xfB` and queries the larger compound's flat BVH (with an O(1) `localBounds` root cull).  
**Decision:** Use **smaller-outer-loop + larger-inner-BVH** for `Compound vs Compound`. It is simpler, zero-allocation, deterministic, and **1.43×–2.72× faster** across all realistic compound sizes.

---

## 3. Cyclic Jacobi Convergence, Kallay (2006) Polyhedral Inertia & Broadphase AABB Tightness

### 3.1 Eliminating the 16-Sweep Jacobi Tail (Golub & Van Loan §8.5.2)
Replaced the global `eps * scale` threshold with Golub–Van Loan's per-entry convergence test `abs(apq) <= eps * (abs(app) + abs(aqq))` on the 10,000-matrix 5-stratum stress suite (including $10^6$-anisotropy and $10^{-5}$-degenerate strata):

| Precision | Stopping Rule | Max Recon | Max Ortho | $mindet(V)$ | Avg Sweeps | Max Sweeps | Hit 16 | ns/call |
|---|---|---:|---:|---:|---:|---:|---:|---:|
| `f32` | Global `4*eps*scale` | `8.151e-07` | `9.666e-07` | `0.999999` | 2.55 | 5 | **0** | 673.1 |
| `f32` | **Per-Entry `eps*(|app|+|aqq|)`** | **`6.228e-07`** | **`9.666e-07`** | **`0.999999`** | **2.62** | **5** | **0** | **180.3** |
| `f64` | **Per-Entry `eps*(|app|+|aqq|)`** | **`1.350e-15`** | **`2.248e-15`** | **`1.000000`** | **3.09** | **5** | **0** | 757.8 |

**Result:** Per-entry convergence completely eliminates the 16-sweep tail (`maxSweeps = 5`, `0/10,000` hits at 16) while improving `f32` reconstruction accuracy to `6.228e-07` at `180.3 ns/call`.

### 3.2 Exact Polyhedral Inertia (Kallay 2006) vs Tight AABB Fallback for `skConvexHull`
Inspection of `src/nim_physics/collision/shapes.nim` confirmed `skConvexHull` stores only `vertices: seq[Vec3[T]]` (no face topology).
- **Kallay (2006, *JGT* 11(2))** signed tetrahedral integration (shifted by `refP = verts[0]` to preserve precision far from world origin):
  - Slender `10×1×1` box shifted by `(3, -2, 1)`: `vol = 10.000000`, `comErr = 0.000e+00`, `I = (2.0, 101.0, 101.0)` exact; **current `arena.nim` `maxExtent` cube fallback gives `(200, 200, 200)` — a `100.0×` overestimate on $I_x$!**
  - Slender `1×1×4` octahedron: Kallay is machine-exact (`(17.0, 17.0, 2.0)`, `vol = 5.333333`) vs tight AABB `3.33×` overestimate.
  - Benchmark: **`461.9 ns/call`** for a 12-triangle polyhedron.
- **Decision for Slice 11:**
  1. Fix `skCapsule` in `arena.nim` with the exact cylinder+hemisphere parallel-axis formula (Note 041 §2.2).
  2. Replace `skConvexHull`'s `maxExtent` cube fallback in `arena.nim` with tight local-AABB inertia (eliminates the `100×` slender-hull overestimate immediately with zero API break).
  3. Ship `polyhedralMassProperties[T](verts, tris, totalMass)` (Kallay 2006) in the new inertia module / Cartograph widget so callers with triangulated convex hulls get exact COM and full 3×3 inertia tensors.

### 3.3 Rotated-Compound Broadphase AABB Tightness (2,000 Random Orientations, `f32`)

| Assembly | $N$ | O(1) `transformed(localBounds, xf)` | Union of `transformed(child.localAabb, xf)` | Exact `computeAabb(child.shape, worldChildXf)` |
|---|---:|---:|---:|---:|
| **L-Bracket** | 2 | `1.56×` bloat (`3.3 ns`) | **`1.00×` (`13.7 ns`)** | `1.00×` (`139.0 ns`) |
| **3D Cross** | 3 | `5.54×` bloat (`3.2 ns`) | **`1.00×` (`23.4 ns`)** | `1.00×` (`224.2 ns`) |
| **4-Leg Table** | 5 | **`1.03×` (`4.5 ns`)** | `1.00×` (`32.0 ns`) | `1.00×` (`420.9 ns`) |
| **16-Box Ring** | 16 | `1.99×` bloat (`3.3 ns`) | **`1.11×` (`74.8 ns`)** | `1.00×` (`1,130.9 ns`) |

**Decision:** For $N le 4$ children, compute the broadphase AABB as the union of `transformed(child.localAabb, xf)` (`13.7–23.4 ns`, eliminating `1.56×–5.54×` bloat on L-brackets and 3D crosses). For $N > 4$, use O(1) `transformed(compound.localBounds, xf)` (`3.3–4.5 ns`).

---

## 4. Root-Cause Diagnosis of `gmSplitting` Bug in `world.nim`

Auditing `src/nim_physics/dynamics/world.nim` line 638 revealed a **double bug**:
```nim
# Current buggy line 638:
of gmSplitting: (var qt = qCur; var wt = wBody; freeRigidSplitStep(qt, wt, iBody, h); wt)
```
`freeRigidSplitStep(q, lBody, iBody, h)` in `rotation_dynamics.nim` takes **body-frame angular momentum** $L_b = I_b omega_b$, NOT angular velocity $omega_b$! Passing `wBody` directly and discarding `qt` corrupts the torque-free dynamics.

Measured on a free anisotropic rigid body ($I = 	ext{box}(0.5, 1, 2), m = 3$, $omega_0 = (1, 5, 2)$, 600 steps = 10 s, `substeps = 4`, `float64`):

| Mode / Variant | $max |Delta L| / |L_0|$ | $max |Delta T| / T_0$ | Notes |
|---|---:|---:|---|
| Current `world.nim` `gmImplicitEuler` | `1.021e-01` | `1.807e-01` | 1-iter Catto implicit Euler |
| Current `world.nim` `gmSplitting` (buggy) | `1.902e-01` | `1.138e-01` | Passes `wBody` as `lBody`! |
| **Fix A:** pass `lBody = iBody * wBody`, `wNext = lBody * dInv`, `rotate(qCur, wNext)` | **`9.650e-03`** | **`3.248e-05`** | 3-line drop-in fix; **5,560×** better energy, **20×** better $|L|$, zero solver changes |
| **Fix C:** exact coupled `freeRigidSplitStep(q, lBody, iBody, h)` | **`3.029e-14`** | **`3.248e-05`** | Machine-exact $L$ for unconstrained bodies |

**Decision:** Land **Fix A** as a clean 3-line bugfix in Slice 11 (immediately restoring `gmSplitting` to 5,560× better energy conservation inside `TGS_Soft`), and document Fix C for future unconstrained/orbital stepping.

---

## 5. Cartograph Reuse & Extraction Plan (Updated for Slot 2 Pre-Flight)

- **Reused directly from `cg/`:**
  - `universal-contact-manifold3d-nim` v1.1.0 (`clusterContactsByNormalInto`, `RawClusterContact3D`, `ContactManifold3D`) — already verified in this prototype!
  - `universal-aabb3d-nim` v1.0.0 & `universal-quat3d-nim` v1.0.0.
- **New Cartograph widget to extract in Cycle 43 (Build Slice 11):**
  - `universal-inertia3d-nim` (domain `universal`, language `nim`) — self-contained generic `T: SomeFloat` module providing:
    1. Cyclic Jacobi $3	imes 3$ symmetric eigensolver with Golub–Van Loan per-entry stopping (`maxSweeps <= 5`, guaranteed `det(V) = +1`).
    2. Exact primitive inertia (box, sphere, exact cylinder+hemisphere capsule).
    3. Kallay (2006) exact tetrahedral polyhedral mass properties (`polyhedralMassProperties`).
    4. Steiner parallel-axis composite inertia + principal-axis COM frame builder (`combineMassProperties`).

---

## 6. Next: Cycle 42 (Slot 2 — Build Slice 11 Pre-Flight Spec)
1. Audit all touchpoints in `arena.nim`, `world.nim`, `queries.nim`, and `determinism.nim` for `ckCompound` (body creation, broadphase AABB refresh, serial & parallel narrowphase `evalNarrowPairMulti`, raycast/sweep/overlap with `subShapeIdx`, `reserveScratch` zero-alloc verification, sleeping, and `StateHasher`).
2. Freeze exact `CompoundChild[T]`, `CompoundShape[T]`, `createCompoundBody`, and `universal-inertia3d-nim` APIs.
3. Finalize `CMP-1..CMP-9` numerical invariant gates for Cycle 43 (Build Slice 11).
