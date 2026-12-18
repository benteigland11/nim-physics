# 043 — Build Slice 11 Pre-Flight Spec: Compound Shapes, Composite Inertia, Kallay Polyhedral Mass & `gmSplitting` Fix

**Cycle:** 42 (Slot 2 — Pre-Flight Specification & Codebase Audit)  
**Date:** 2026-12-18  
**Targets:** Build Slice 11 (Cycle 43, Slot 3)  
**Synthesizes:** `041-compound-shapes-composite-inertia-and-bvh-dispatch.md`, `042-compound-narrowphase-dual-bvh-kallay-and-gmsplitting.md`, and live audit of `src/nim_physics/`

---

## 1. Scope of Build Slice 11

Deliver production-grade multi-convex rigid bodies (`ckCompound`) across Layers 0, 2, and 3 at **zero steady-state heap allocations**, **100% bitwise `T=1..8` determinism**, and **zero hot-solver overhead** (preserving diagonal `BodySim.invInertiaBody`), plus exact primitive/polyhedral inertia and the `gmSplitting` bugfix:

1. **`src/nim_physics/math/inertia.nim`** — Extend with Golub–Van Loan cyclic Jacobi 3×3 eigensolver (`symEigen3x3`, `det(V) = +1`), exact volume-weighted `capsuleInertia`, Kallay (2006) `polyhedralMassProperties`, `primitiveMassProperties`, and Steiner parallel-axis `combineMassProperties`.
2. **`src/nim_physics/collision/shapes.nim`** — Add optional `hullTris*: seq[array[3, int32]]` to `skConvexHull` (backward-compatible default `@[]`) so convex hulls with face topology use exact Kallay inertia and point-cloud-only hulls use tight AABB inertia instead of the `100×` bounding-cube overestimate.
3. **`src/nim_physics/collision/compound.nim`** *(new)* — `CompoundChild[T]`, `CompoundBvhNode[T]`, `CompoundShape[T]`, `CompoundBuildResult[T]`, principal-axis COM re-centering `buildCompoundShape`, `N <= 4` linear / `N > 4` flat binned-SAH BVH child dispatch, `computeCompoundAabb` (`N <= 4` per-child union, `N > 4` O(1) root bounds), `queryCompoundAabbInto`, `raycastCompound`, `sweepCompound`, and `compoundWorldTransform`.
4. **`src/nim_physics/collision/compound_narrowphase.nim`** *(new)* — `{.gcsafe.}` zero-allocation `collideCompoundVsConvex`, `collideCompoundVsCompound` (smaller-outer-loop + larger-inner-BVH), `collideCompoundVsTriMesh`, and `collideCompoundVsHeightField`, reusing `cg/universal_contact_manifold3d_nim` v1.1.0 `clusterContactsByNormalInto`.
5. **`src/nim_physics/dynamics/arena.nim`** — Add `ckCompound` to `ColliderKind`, fix `computeBodyInvInertia` for `skCapsule` (exact volume-weighted) and `skConvexHull` (Kallay when `hullTris.len > 0`, else tight AABB), and add `setBodyMassProperties`.
6. **`src/nim_physics/dynamics/world.nim`** — `compounds*: seq[CompoundShape[T]]`, `createCompoundBody`, `WorldRayHit.subShapeIdx` / `WorldSweepHit.subShapeIdx` (default `-1'i32`), `computeBodyAabb` `ckCompound` branch, fix all 3 dynamic broadphase sites + CCD sweep for `ckCompound`, add all 7 compound pair branches in `evalNarrowPairMulti`, add `ckCompound` branches in `raycast` and `sweepShape`, and land 3-line **Fix A** for `gmSplitting`.
7. **`src/nim_physics.nim`** — Import & export `compound` and `compound_narrowphase`.
8. **`tests/test_compound_and_inertia.nim`** *(new)* — Full `CMP-1 .. CMP-10` unit & numerical invariant suite across `float32` and `float64`.
9. **`benchmarks/bench_suite.nim`** — Add `compound_tables_8` scenario verified under `nimble bench_allocs` (`0.00 allocs/step`, bitwise `T=1..8` hash equality).
10. **Cartograph extraction:** Extract, validate, and check in `universal-inertia3d-nim` v1.0.0.

---

## 2. Live Codebase Integration Audit — 8 Traps Caught Before Coding

Auditing the live lines of `arena.nim`, `shapes.nim`, `world.nim`, and `tri_narrowphase.nim` caught 8 concrete traps that must be handled cleanly in Slot 3:

| # | Live Location | Trap | Exact Slice 11 Fix |
|---|---|---|---|
| **1** | `world.nim:663` (`refreshBroadphase`), `world.nim:785` (`finishStepPostSolve`), `world.nim:1351` (`refreshBroadphaseParallel`) | All 3 dynamic broadphase update sites call `computeAabb(w.arena.sims[i].shape, xf)` directly instead of `w.computeBodyAabb(i)`! For `ckCompound`, `sim.shape` is a 1 cm dummy sphere, so the body's BVH proxy would collapse after step 1. | Replace all 3 sites with `var ab = w.computeBodyAabb(i)`. Also verify `computeBodyAabb` is `{.inline, gcsafe.}` so `refreshBroadphaseParallel` compiles cleanly. |
| **2** | `world.nim:761` (`finishStepPostSolve` CCD loop) | Calls `w.sweepShape(w.arena.sims[i].shape, xf, disp, T(1), handle)` directly, which would sweep the 1 cm dummy sphere for `ckCompound`. | Branch on `w.arena.sims[i].colliderKind`: for `ckCompound`, loop children `c in 0 ..< cmp.children.len`, sweep each child at `xf * cmp.children[c].localXf`, and take the minimum `hit.fraction`. |
| **3** | `compound_narrowphase.nim` (post-clustering) | `collideWithSpeculative` / `collideShapes` computes `localA`/`localB` relative to the *child* transform, NOT the parent body's COM transform. | After `clusterContactsByNormalInto`, unconditionally recompute `localA = transformPoint(invXfA, worldA)` and `localB = transformPoint(invXfB, worldB)` for every clustered contact point before returning `ContactManifold[T]`. |
| **4** | `world.nim:712–748` (`evalNarrowPairMulti`) | Asymmetric normal sign convention: `collideWithSpeculative(A, B)` returns `A -> B`, whereas `collideConvexVsTriMesh(convex, mesh)` and `collideConvexVsHeightField(convex, hf)` return `terrain -> convex`. | Enforce the **`A -> B` invariant** across all 7 new compound pair branches (exact table in §3.4 below). Flip via `flipManifoldAB` whenever `ckA == ckCompound` collides against `ckTriMesh`/`ckHeightField` or when `ckA == ckConvex` and `ckB == ckCompound`. |
| **5** | `shapes.nim:24` (`skConvexHull`) & `arena.nim:158` | `skConvexHull` currently stores only `vertices: seq[Vec3[T]]` (no face triangles). Kallay (2006) requires oriented closed triangles `tris`. | Add `hullTris*: seq[array[3, int32]]` to `skConvexHull` (default `@[]`) plus `convexHullShape(vertices, tris, convexRadius)` overload. In `primitiveMassProperties` / `computeBodyInvInertia`: if `hullTris.len > 0` use exact Kallay `polyhedralMassProperties`; if empty, use tight AABB extents `(bmax - bmin) * 0.5` instead of bounding cube `maxExtent`. |
| **6** | `world.nim:1678` (`stepParallel` narrowphase workers) | `evalNarrowPairMulti` runs concurrently across worker threads with `ptr PhysicsWorld[T]`. Heap allocations or writes to `w.scratch` inside narrowphase would race or break `0.00 allocs/step`. | Mark every function in `compound.nim` and `compound_narrowphase.nim` `{.gcsafe.}`. Use stack-only arrays: `MaxRawCompoundContacts = 128` (`array[128, RawClusterContact3D[T]]` ≈ 8 KB) and `MaxCompoundBvhStack = 64`, `MaxCandidateChildren = 128`. Zero heap allocs. |
| **7** | `world.nim:230` (`destroyBody`) & `arena.nim:48` (`staticColliderIdx`) | `destroyBody` swap-removes `sims[dIdx] = sims[lastIdx]` and calls `w.computeBodyAabb(lastIdx)`. | Reuse `BodySim.staticColliderIdx` for `ckCompound` (pointing into `w.compounds`, append-only like `staticMeshes`/`heightFields`). Swap-remove preserves `sims[lastIdx].staticColliderIdx` intact and `computeBodyAabb(lastIdx)` remains valid. |
| **8** | `world.nim:638` (`integrateBodyForces` `gmSplitting`) | Passes `wBody` to `freeRigidSplitStep(qt, wt, iBody, h)` which actually takes body-frame angular momentum `lBody = iBody * wBody`, and discards `qt`. | Apply **Fix A** (3 lines): `var qt = qCur; var lBody = vec3(iBody.x * wBody.x, iBody.y * wBody.y, iBody.z * wBody.z); freeRigidSplitStep(qt, lBody, iBody, h); vec3(lBody.x * dInv.x, lBody.y * dInv.y, lBody.z * dInv.z)`. Restores 5,560× better energy conservation (`3.25e-5`) in `TGS_Soft`. |

---

## 3. Frozen Module API Specification

### 3.1 `src/nim_physics/math/inertia.nim` (and `universal-inertia3d-nim`)

```nim
type
  SymEigen3*[T: SomeFloat] = object
    eigenvalues*: Vec3[T]   ## Principal values (sorted descending or canonical)
    eigenvectors*: Mat3[T]  ## Columns are right-handed orthonormal eigenvectors (det = +1)
    sweeps*: int            ## Cyclic Jacobi sweeps taken (<= 5 typical)

  MassProperties*[T: SomeFloat] = object
    mass*: T
    com*: Vec3[T]           ## Center of mass in input/authoring frame
    inertiaAtCom*: Mat3[T]  ## Symmetric 3x3 inertia tensor about com in authoring frame
    principalInertia*: Vec3[T] ## Diagonal principal moments about com
    principalRot*: Quat[T]  ## Rotation from principal-axis frame to authoring frame

func symEigen3x3*[T: SomeFloat](a: Mat3[T]; maxSweeps: int = 16): SymEigen3[T] {.gcsafe.}
  ## Golub & Van Loan §8.5.2 cyclic Jacobi with per-entry stopping:
  ##   abs(apq) <= eps * sqrt(abs(app * aqq)) (eps = 1e-7 f32, 1e-15 f64).
  ## Always enforces det(eigenvectors) = +1 (flips 3rd column if det < 0).

func capsuleInertia*[T: SomeFloat](mass, halfHeight, radius: T): Vec3[T] {.inline, gcsafe.}
  ## Exact solid Y-axis capsule (cylinder of length 2*halfHeight + two hemispheres of radius r),
  ## volume-weighted: V_c = pi*r^2*h, V_s = (4/3)*pi*r^3, m_c = m*V_c/(V_c+V_s), m_s = m - m_c.

func polyhedralMassProperties*[T: SomeFloat](
  verts: openArray[Vec3[T]];
  tris: openArray[array[3, int32]];
  density: T = T(1);
): MassProperties[T] {.gcsafe.}
  ## Kallay (2006) exact signed-tetrahedron mass, COM, and inertia tensor about COM
  ## + principal-axis diagonalization via symEigen3x3.

func primitiveMassProperties*[T: SomeFloat](
  shape: ConvexShape[T];
  mass: T;
): MassProperties[T] {.gcsafe.}
  ## Exact mass properties for skSphere, skBox, skCapsule, and skConvexHull
  ## (Kallay if hullTris.len > 0, else tight AABB inertia).

func combineMassProperties*[T: SomeFloat](
  parts: openArray[tuple[props: MassProperties[T], localXf: Transform[T]]];
): MassProperties[T] {.gcsafe.}
  ## Parallel-axis (Steiner) composition of N parts into total mass, COM,
  ## authoring-frame inertiaAtCom, and diagonalized (principalInertia, principalRot).
```

### 3.2 `src/nim_physics/collision/compound.nim`

```nim
const
  CompoundBvhThreshold* = 4       ## N <= 4: linear scan; N > 4: flat binned-SAH BVH
  CompoundBvhLeafCap* = 2
  CompoundBvhBins* = 12
  MaxCompoundBvhStack* = 64
  MaxCandidateChildren* = 128

type
  CompoundChildInput*[T: SomeFloat] = object
    shape*: ConvexShape[T]
    localXf*: Transform[T]
    mass*: T                      ## Explicit child mass (> 0 for dynamic; 0 for static)
    userData*: uint32

  CompoundChild*[T: SomeFloat] = object
    shape*: ConvexShape[T]
    localXf*: Transform[T]        ## Re-centered into parent principal-axis COM frame
    localAabb*: Aabb[T]           ## Tight AABB of shape at localXf in parent frame
    userData*: uint32

  CompoundBvhNode*[T: SomeFloat] = object
    bmin*: Vec3[T]
    bmax*: Vec3[T]
    leftOrFirst*: int32           ## > 0: right child index (left = idx+1); leaf: first childOrder idx
    count*: int32                 ## 0 = internal, > 0 = leaf child count

  CompoundShape*[T: SomeFloat] = object
    children*: seq[CompoundChild[T]]
    childOrder*: seq[int32]       ## Leaf permutation for BVH (empty when children.len <= 4)
    nodes*: seq[CompoundBvhNode[T]]
    localBounds*: Aabb[T]         ## Tight union of all child localAabbs in parent COM frame

  CompoundBuildResult*[T: SomeFloat] = object
    compound*: CompoundShape[T]
    massProps*: MassProperties[T] ## com & principalRot map authoring frame -> body COM frame

  CompoundRayHit*[T: SomeFloat] = object
    hit*: bool
    subShapeIdx*: int32
    fraction*: T
    point*: Vec3[T]
    normal*: Vec3[T]

func buildCompoundShape*[T: SomeFloat](
  inputs: openArray[CompoundChildInput[T]];
  recenterToCom: bool = true;
): CompoundBuildResult[T]
  ## Computes exact Steiner composite inertia + principal-axis frame.
  ## When recenterToCom = true (default for dynamic bodies):
  ##   comXf = transform(massProps.principalRot, massProps.com)
  ##   child.localXf = inverse(comXf) * input.localXf
  ## Builds flat binned-SAH BVH when inputs.len > CompoundBvhThreshold.

func compoundWorldTransform*[T: SomeFloat](
  authoringXf: Transform[T];
  massProps: MassProperties[T];
): Transform[T] {.inline, gcsafe.}
  ## Converts an authoring-frame world pose into the COM/principal-axis body pose:
  ##   authoringXf * transform(massProps.principalRot, massProps.com)

func computeCompoundAabb*[T: SomeFloat](
  cmp: CompoundShape[T];
  xf: Transform[T];
): Aabb[T] {.inline, gcsafe.}
  ## N <= 4: union of transformed(child.localAabb, xf) (eliminates up to 5.54x bloat).
  ## N > 4: O(1) transformed(cmp.localBounds, xf).

func queryCompoundAabbInto*[T: SomeFloat](
  cmp: CompoundShape[T];
  localQuery: Aabb[T];
  outIndices: var openArray[int32];
): int {.gcsafe.}

func raycastCompound*[T: SomeFloat](
  cmp: CompoundShape[T];
  xf: Transform[T];
  origin, dir: Vec3[T];
  maxFraction: T = T(1);
): CompoundRayHit[T] {.gcsafe.}
```

### 3.3 `src/nim_physics/collision/compound_narrowphase.nim`

```nim
const
  MaxPairManifolds* = MaxTerrainManifolds  ## 4 (verified sufficient in Note 042)
  MaxRawCompoundContacts* = 128

func mixCompoundFeatureId*(base: uint64; childA, childB: int32): uint64 {.inline, gcsafe.} =
  (uint64(uint16(childA)) shl 48) or (uint64(uint16(childB)) shl 32) or (base and 0xFFFF_FFFF'u64)

func collideCompoundVsConvex*[T: SomeFloat](
  cmpA: CompoundShape[T]; xfA: Transform[T];
  shapeB: ConvexShape[T]; xfB: Transform[T];
  speculativeMargin: T;
  outManifolds: var array[MaxPairManifolds, ContactManifold[T]];
): int {.gcsafe.}
  ## Normal points A (compound) -> B (convex).
  ## Transforms B's AABB (+speculativeMargin) into A's local frame, queries children
  ## via queryCompoundAabbInto, collides each candidate with collideWithSpeculative,
  ## packs mixCompoundFeatureId(pt.featureId, childA, 0), clusters via
  ## cg/universal_contact_manifold3d_nim clusterContactsByNormalInto, and recomputes
  ## localA/localB in parent COM frames (inverse(xfA), inverse(xfB)).

func collideCompoundVsCompound*[T: SomeFloat](
  cmpA: CompoundShape[T]; xfA: Transform[T];
  cmpB: CompoundShape[T]; xfB: Transform[T];
  speculativeMargin: T;
  outManifolds: var array[MaxPairManifolds, ContactManifold[T]];
): int {.gcsafe.}
  ## Normal points A -> B.
  ## Root-culls via localBounds, iterates smaller compound's children in outer loop
  ## (swapping if B.len < A.len and flipping back so normal stays A -> B), transforms
  ## each outer child AABB once into the larger compound's local frame, queries
  ## inner BVH, collides candidates, clusters, and recomputes parent-COM localA/localB.

func collideCompoundVsTriMesh*[T: SomeFloat](
  cmp: CompoundShape[T]; xfCmp: Transform[T];
  mesh: StaticTriMesh[T]; xfMesh: Transform[T];
  speculativeMargin: T;
  outManifolds: var array[MaxPairManifolds, ContactManifold[T]];
): int {.gcsafe.}
  ## Normal points mesh -> compound (matching collideConvexVsTriMesh convention!).

func collideCompoundVsHeightField*[T: SomeFloat](
  cmp: CompoundShape[T]; xfCmp: Transform[T];
  hf: HeightField[T]; xfHf: Transform[T];
  speculativeMargin: T;
  outManifolds: var array[MaxPairManifolds, ContactManifold[T]];
): int {.gcsafe.}
  ## Normal points heightfield -> compound (matching collideConvexVsHeightField convention!).
```

### 3.4 `evalNarrowPairMulti` Normal Sign Table (`A -> B` Invariant)

| `ckA` | `ckB` | Call | Flip Result? |
|---|---|---|---|
| `ckCompound` | `ckConvex` | `collideCompoundVsConvex(cmpA, xfA, shapeB, xfB, ...)` | **No** (already `A -> B`) |
| `ckConvex` | `ckCompound` | `collideCompoundVsConvex(cmpB, xfB, shapeA, xfA, ...)` | **Yes** (`flipManifoldAB`) |
| `ckCompound` | `ckCompound` | `collideCompoundVsCompound(cmpA, xfA, cmpB, xfB, ...)` | **No** (already `A -> B`) |
| `ckTriMesh` | `ckCompound` | `collideCompoundVsTriMesh(cmpB, xfB, meshA, xfA, ...)` | **No** (`mesh -> cmp` = `A -> B`) |
| `ckCompound` | `ckTriMesh` | `collideCompoundVsTriMesh(cmpA, xfA, meshB, xfB, ...)` | **Yes** (`flipManifoldAB`) |
| `ckHeightField` | `ckCompound` | `collideCompoundVsHeightField(cmpB, xfB, hfA, xfA, ...)` | **No** (`hf -> cmp` = `A -> B`) |
| `ckCompound` | `ckHeightField` | `collideCompoundVsHeightField(cmpA, xfA, hfB, xfB, ...)` | **Yes** (`flipManifoldAB`) |

### 3.5 `PhysicsWorld[T]` Compound Creation & Query Additions

```nim
proc createCompoundBody*[T: SomeFloat](
  w: var PhysicsWorld[T];
  built: CompoundBuildResult[T];
  kind: BodyType = btDynamic;
  authoringPos: Vec3[T] = zeroVec3[T]();
  authoringRot: Quat[T] = identityQuat[T]();
  linVel: Vec3[T] = zeroVec3[T]();
  angVel: Vec3[T] = zeroVec3[T]();
  friction: T = T(0.5);
  restitution: T = T(0.0);
  linDamping: T = T(0.0);
  angDamping: T = T(0.0);
  gravityScale: T = T(1.0);
  userData: uint64 = 0'u64;
  ccdEnabled: bool = false;
): BodyHandle
  ## Automatically shifts authoring (pos, rot) into COM/principal-axis frame via
  ## compoundWorldTransform, installs exact diagonal invInertiaBody from
  ## built.massProps.principalInertia, stores built.compound in w.compounds,
  ## and inserts tight computeBodyAabb proxy into w.bvh.
```

`WorldRayHit[T]` and `WorldSweepHit[T]` add `subShapeIdx*: int32` (set to `-1'i32` for `ckConvex`/`ckTriMesh`/`ckHeightField` and to `hit.subShapeIdx` for `ckCompound`).

---

## 4. Frozen Numerical Invariant Gates (`CMP-1 .. CMP-10`)

Every gate must pass for **both `float32` and `float64`**, under both `--mm:arc` and `--mm:orc`, in Debug and Release:

| Gate | Description | Pass Criterion |
|---|---|---|
| **CMP-1** | **Jacobi 3×3 Eigensolver** (`symEigen3x3`) across 1,000 random PSD tensors including degenerate & `1e6`-anisotropy | Reconstruction `||V D V^T - A||_F / ||A||_F < 1e-5` (f32) / `1e-13` (f64), `||V^T V - I||_F < 1e-5` / `1e-13`, `det(V) > 0`, `sweeps <= 8`. |
| **CMP-2** | **Exact Primitive & Kallay Polyhedral Inertia** | `capsuleInertia` matches analytical volume-weighted cylinder+hemispheres to `1e-6`/`1e-14`. `polyhedralMassProperties` on triangulated box, regular tetrahedron, and thin 10:1:0.1 slab matches closed-form mass/COM/inertia to `1e-5`/`1e-12`. |
| **CMP-3** | **Steiner Composite Inertia & Rotational Invariance** | 8-octant symmetric cube assembly equals analytical single-cube inertia to `1e-5`/`1e-13`. Rotating all child inputs by arbitrary `Q` preserves eigenvalues to `1e-5`/`1e-12` and rotates `com` by `Q`. |
| **CMP-4** | **Compound BVH Exactness (`N = 4, 8, 16, 64`)** | `queryCompoundAabbInto` and `raycastCompound` match brute-force linear child scan with 100% identical index sets and hit fractions (`<= 1e-6`) across 500 random queries. |
| **CMP-5** | **4-Leg & 8-Leg Table Multi-Leg Stability** (300 steps, `substeps=4`, `dt=1/60`) | Settled height error `< 1e-3 m`, tilt `< 0.05 deg`, residual `|v| < 1e-3 m/s`, 4-leg warm-start hit rate `> 80%`. |
| **CMP-6** | **L-Bracket Floor+Wall Corner** (multi-normal clustering) | Splits cleanly into 2 normal-cone manifolds (`maxM >= 2`), no floor/wall tunneling (`xMin > -2.01`, `yMin > -0.01`), settles to `|v| < 1e-3 m/s`. |
| **CMP-7** | **`Compound vs Compound` 2-Table Dynamic Stack** | Top table rests stably on bottom table for 300 steps with tilt `< 0.1 deg` and `|v| < 1e-3 m/s`. |
| **CMP-8** | **`Compound vs StaticTriMesh` & `Compound vs HeightField`** | 4-leg table settles stably on both terrain types with `< 1e-3 m` penetration, `< 0.1 deg` tilt, and correct normal sign regardless of body creation order (`ia < ib` and `ia > ib`). |
| **CMP-9** | **`gmSplitting` Fix A Energy & Angular Momentum** (free anisotropic rigid body & torque-free compound, 600 steps, `float64`) | `max |Delta T| / T_0 < 1e-4` and `max |Delta L| / |L_0| < 2e-2` inside `PhysicsWorld` with `gmSplitting` (verifying the 5,560× improvement over the buggy code). |
| **CMP-10** | **Raycast/Sweep `subShapeIdx`, Determinism & Zero-Alloc** | `world.raycast` & `world.sweepShape` return exact child `subShapeIdx`; `worldStateHash` is 100% bitwise identical across `T=1..8` in `stepParallel`; `nimble bench_allocs` reports `0.00 allocs/step` on `compound_tables_8`. |

---

## 5. Cartograph Search, Reuse & Extraction Plan

Searched `.cartograph/library/` (24 Nim widgets under `universal/`; no physics department in `.cartograph/departments/`):

- **Reused directly from `cg/`:**
  - `universal-contact-manifold3d-nim` v1.1.0 (`clusterContactsByNormalInto`, `RawClusterContact3D`, `ContactManifold3D`, `MaxNormalClusters3D = 4`, `MaxClusterRawContacts3D = 128`) — exact fit for `compound_narrowphase.nim` with zero modifications.
  - `universal-aabb3d-nim` v1.0.0 & `universal-quat3d-nim` v1.0.0 — already backing Layer 0 `aabb.nim` / `quat.nim`.
- **Evaluated & honestly NOT reused:**
  - `universal-static-bvh3d-nim` v1.0.0 — specialized for triangle meshes (`verts`, `indices`, `faceNormals`, `activeEdges`). Not suitable for generic child-AABB indexing without fake triangles, so `CompoundShape` uses a dedicated ~70-line flat binned-SAH child-AABB BVH.
- **New widget to extract in Cycle 43 (Build Slice 11):**
  - `universal-inertia3d-nim` (`cartograph create inertia3d --domain universal --language nim`) — standalone generic `T: SomeFloat` module providing `symEigen3x3` (Golub–Van Loan Jacobi, `det = +1`), `boxInertia`, `sphereInertia`, `capsuleInertia`, `polyhedralMassProperties` (Kallay 2006), and `combineMassProperties` (Steiner parallel-axis). Validate via `cartograph validate` and check in via `cartograph checkin` only when all checks pass.
