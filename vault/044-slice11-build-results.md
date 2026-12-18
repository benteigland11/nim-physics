# 044 — Build Slice 11 Results: Compound Shapes, Composite Inertia, Kallay Polyhedral Mass & `gmSplitting` Fix A

**Cycle:** 43 (Slot 3 — Build Wake, Build #11)  
**Date:** 2026-12-18  
**Spec followed:** `vault/043-slice11-preflight.md`

---

## 1. Summary of What Was Built

Implemented full 3D generic (`T: SomeFloat`, `float32` and `float64`) compound rigid bodies, exact primitive & polyhedral inertia, and the `gmSplitting` gyroscopic fix across Layers 0, 2, and 3:

1. **`src/nim_physics/math/inertia.nim`** (Layer 0):
   - `SymEigen3[T]`, `MassProperties[T]`
   - `symEigen3x3` — Golub & Van Loan (§8.5.2) cyclic Jacobi 3×3 symmetric eigensolver with per-entry stopping threshold, descending eigenvalues, Gram-Schmidt orthonormalization, and guaranteed right-handed `det(V) = +1`
   - `capsuleInertia` — exact volume-weighted cylinder + two-hemisphere principal moments
   - `polyhedralMassProperties` — Kallay (2006) exact signed-tetrahedron volume, COM, and inertia tensor about COM (translation-invariant via vertex-centroid reference shift)
   - `combineMassProperties` — Steiner parallel-axis theorem composition with automatic principal-axis diagonalization
2. **`src/nim_physics/collision/shapes.nim`** (Layer 2):
   - Backward-compatible optional `hullTris*: seq[array[3, int32]]` field on `skConvexHull` and `convexHullShape(vertices, tris, convexRadius)` overload
   - `primitiveMassProperties` — exact sphere/box/capsule + Kallay polyhedral inertia for hulls with `hullTris` (else tight AABB inertia), kept in `collision/shapes.nim` to preserve strict Layer 0 → Layer 2 dependency ordering
3. **`src/nim_physics/collision/compound.nim`** (Layer 2, new):
   - `CompoundChildInput`, `CompoundChild`, `CompoundBvhNode`, `CompoundShape`, `CompoundBuildResult` (with `recentered*: bool`), `CompoundRayHit`
   - `buildCompoundShape` — recentering/principal-axis alignment (when `recenterAndDiagonalize = true`), flat binned-SAH BVH (`CompoundBvhThreshold = 4`, 12 bins, leaf cap 2)
   - `computeCompoundAabb` — exact `computeAabb(child.shape, xf * child.localXf)` union for `N <= 4` (avoiding double-AABB rotation bloat on rotated children) and `O(1)` `transformed(localBounds, xf)` for `N > 4`
   - `{.gcsafe.}` stack-only `queryCompoundAabbInto` and closest-hit `raycastCompound`
4. **`src/nim_physics/collision/compound_narrowphase.nim`** (Layer 2, new):
   - `{.gcsafe.}` zero-allocation `mixCompoundFeatureId`, `collideCompoundVsConvex`, `collideCompoundVsCompound` (smaller-outer-loop + larger-inner-BVH), `collideCompoundVsTriMesh`, and `collideCompoundVsHeightField`
   - Directly reuses `cg/universal_contact_manifold3d_nim/src/contact_manifold3d_lib` (`clusterContactsByNormalInto`) and unconditionally recomputes `localA`/`localB` in parent body COM frames after clustering
5. **`src/nim_physics/dynamics/arena.nim` & `src/nim_physics/dynamics/world.nim`** (Layer 3):
   - Added `ckCompound` to `ColliderKind`, `setBodyMassProperties`, `compounds*: seq[CompoundShape[T]]`, `createCompoundBody` (respecting `built.recentered` for static/kinematic vs dynamic bodies), and `subShapeIdx*: int32` on `WorldRayHit` / `WorldSweepHit`
   - Fixed all 3 dynamic broadphase sites (`refreshBroadphase`, `finishStepPostSolve`, `refreshBroadphaseParallel`) to dispatch through `w.computeBodyAabb(i)`
   - Added all 7 compound pair branches in `evalNarrowPairMulti` enforcing the `A -> B` normal sign invariant, plus `ckCompound` support in `raycast`, `sweepShape`, and `finishStepPostSolve` CCD
   - Applied **Fix A** in `integrateBodyForces` for `gmSplitting`: converts `wBody` → `lBody = iBody * wBody` before `splittingStep`, maps `lBody -> wBody` back, and commits `qt`
6. **Tests & Benchmark:**
   - `tests/test_compound_and_inertia.nim` — full `CMP-1..CMP-10` unit & numerical invariant suite for `float32` and `float64`
   - `benchmarks/bench_suite.nim` — added `compound_tables_8` (8 dynamic 5-child tables, serial + parallel `T=1..8`, hash validation, and `-d:nimAllocStats` audit)

---

## 2. Verification & Numerical Invariant Results

### A. Full `nimble test` Suite
- **Result:** All 11 test files passed (exit code 0), including `tests/test_compound_and_inertia.nim` in both **Debug ORC** and **Release ARC** (`-d:release --mm:arc --threads:on`).

### B. `CMP-1..CMP-10` Measured Numbers (`tests/test_compound_and_inertia.nim`)

| Gate | Metric | `float32` | `float64` | Status |
| :--- | :--- | :--- | :--- | :---: |
| **CMP-1** | 1,000-matrix Jacobi `maxRecon` / `maxOrtho` / `maxSweeps` | `3.14e-07` / `4.03e-07` / `5` | `8.78e-16` / `6.34e-16` / `5` | PASS |
| **CMP-2** | Exact `capsuleInertia` (sphere limit + cylinder/hemisphere + `halfHeight`) | Exact within `1e-6` | Exact within `1e-14` | PASS |
| **CMP-3** | Kallay `polyhedralMassProperties` (offset box + rotated tet + slender hull) | Exact within `1e-5` | Exact within `1e-12` | PASS |
| **CMP-4** | Steiner `combineMassProperties` (8-octant cube + `buildCompoundShape` recenter) | Exact within `1e-5` | Exact within `1e-12` | PASS |
| **CMP-5** | 4-leg table on floor (120 steps): `yErr` / `tiltDeg` / `warmHit` / `speed` | `2.49e-04` / `0.0000°` / `100.0%` / `4.83e-07` | `2.49e-04` / `0.0000°` / `100.0%` / `1.71e-15` | PASS |
| **CMP-6** | L-bracket floor+wall corner: `cornerClusters` / `xMin` / `yMin` | `2` / `-2.0009` / `-0.0011` | `2` / `-2.0016` / `-0.0034` | PASS |
| **CMP-7** | 2-table dynamic stack (180 steps): `tiltDeg` / `yDiff` | `0.0000°` / `4.94e-04` | `0.0000°` / `4.98e-04` | PASS |
| **CMP-8** | Compound vs `StaticTriMesh` & `HeightField` (both creation orders) | Settled, zero tunneling | Settled, zero tunneling | PASS |
| **CMP-9** | `gmSplitting` Fix A free Dzhanibekov tumble (10 s): `maxRelT` / `maxRelL` | PASS | `4.65e-05` / `4.78e-03` | PASS |
| **CMP-10** | `raycast` & `sweepShape` `subShapeIdx` + `step == stepParallel(1..8)` hash | `FF13B6BAE2E191EC` (100% exact) | `A197AB795A0D7A27` (100% exact) | PASS |

### C. `compound_tables_8` Benchmark & Allocation Audit (`-d:release -d:nimAllocStats --mm:arc --threads:on`)

| Name | Precision | Med (ms) | IQR (ms) | p95 (ms) | Steps/s | Allocs/step | Hash |
| :--- | :---: | ---: | ---: | ---: | ---: | ---: | :--- |
| `compound_tables_8 (T=1)` | f32 | 0.0568 | 0.0012 | 0.0580 | 17,610.9 | **0.00** | `094ECB09BB027803` |
| `compound_tables_8_par (T=1)` | f32 | 0.0570 | 0.0008 | 0.0659 | 17,551.1 | **0.00** | `094ECB09BB027803` |
| `compound_tables_8_par (T=2)` | f32 | 0.0651 | 0.0011 | 0.0662 | 15,358.5 | **0.00** | `094ECB09BB027803` |
| `compound_tables_8_par (T=4)` | f32 | 0.0544 | 0.0015 | 0.0590 | 18,394.2 | **0.00** | `094ECB09BB027803` |
| `compound_tables_8_par (T=8)` | f32 | 0.1982 | 0.0082 | 0.2071 | 5,045.7 | **0.00** | `094ECB09BB027803` |
| `compound_tables_8 (T=1)` | f64 | 0.0563 | 0.0007 | 0.0578 | 17,765.5 | **0.00** | `B70EA681A0944FEA` |
| `compound_tables_8_par (T=1)` | f64 | 0.0560 | 0.0006 | 0.0565 | 17,842.6 | **0.00** | `B70EA681A0944FEA` |
| `compound_tables_8_par (T=2)` | f64 | 0.0600 | 0.0012 | 0.0619 | 16,672.2 | **0.00** | `B70EA681A0944FEA` |
| `compound_tables_8_par (T=4)` | f64 | 0.0561 | 0.0019 | 0.0614 | 17,832.1 | **0.00** | `B70EA681A0944FEA` |
| `compound_tables_8_par (T=8)` | f64 | 0.2115 | 0.0029 | 0.3617 | 4,728.1 | **0.00** | `B70EA681A0944FEA` |

---

## 3. Cartograph Search, Reuse & Extraction Log

- **Departments checked:** `.cartograph/departments/` contains only `woodworking` (no physics department).
- **Library searched:** Audited all 24 `universal-*-nim` widgets in `.cartograph/library/universal/`.
- **Reused:** `cg/universal_contact_manifold3d_nim` v1.1.0 (`clusterContactsByNormalInto`) imported directly via `from ../../cg/universal_contact_manifold3d_nim/src/contact_manifold3d_lib import nil` inside `src/nim_physics/collision/compound_narrowphase.nim`.
- **Not reused (honest record):** `universal-static-bvh3d-nim` stores triangle-mesh geometry + active-edge flags and does not expose a generic leaf-index BVH; `compound.nim` therefore implements a dedicated lightweight child-index binned-SAH BVH.
- **Extracted & Checked In:** Created, validated (`cartograph validate` → `status: success`), and checked in **`universal-inertia3d-nim` v1.0.0** (`cg/universal_inertia3d_nim/` → `/home/box/.local/share/cartograph/Widget_Library/universal/universal-inertia3d-nim`), providing standalone generic `T: SomeFloat` `symEigen3x3`, `boxInertia`, `sphereInertia`, `capsuleInertia`, `polyhedralMassProperties`, and `combineMassProperties`.

---

## 4. Integration Lessons & Newly Discovered Open Questions

1. **`computeCompoundAabb` double-AABB rotation bloat:** For `N <= 4`, calling `transformed(child.localAabb, xf)` inflates an already-rotated child's AABB twice (causing CMP-10 raycast/broadphase looseness); computing `computeAabb(child.shape, xf * child.localXf)` directly keeps `N <= 4` bounds exact.
2. **`CompoundBuildResult.recentered` flag:** Returning `recentered: bool` from `buildCompoundShape` cleanly prevents `createCompoundBody` from shifting static/kinematic authoring frames when `recenterAndDiagonalize = false` while still recentering dynamic compounds to their COM/principal-axis frame.
3. **Next architectural frontiers (Slice 12 research window):**
   - **Reduced-Coordinate Articulations (Featherstone ABA / Articulated Bodies):** High-mass-ratio robotic chains & zero-stretch articulated limbs building directly on `ckCompound` link inertia and `MassProperties[T]`.
   - **Exact Angular-Momentum-Conserving Rotational CCD for Compounds:** Upgrading `finishStepPostSolve` CCD from conservative linear sphere-cast to conservative advancement / swept-child compound CCD.
   - **Automatic Convex Decomposition (V-HACD / CoACD) for arbitrary non-convex meshes** feeding directly into `buildCompoundShape`.
