# 011 — Collision & Broadphase Build Slice 3 Pre-Flight

*Cycle 10 · Slot 2 (research / pre-flight) · 2026-12-17.* Finalizes the exact module layout, API spec, numerical invariant tolerances, empirical EPA precision decisions, and Cartograph reuse/extraction plan for **Build Slice 3 (Cycle 11, Slot 3)**, refining `003-collision-and-broadphase.md` against the implemented Layer 0 (`math/`) and Layer 1 (`determinism.nim`) codebase.

## 1. Scope

Before implementing Layer 2 (`src/nim_physics/collision/`) in Cycle 11, this pre-flight resolves four concrete engineering details:
1. Updating Dynamic AABB Tree SAH insertion to Erin Catto's March 2025 Box2D v3 single-descent greedy heuristic with optimistic lower-bound clamping.
2. Empirically testing **EPA `float64` polytope promotion** and **local-origin shifting** in Nim 2.4.4 (`--mm:arc -d:release -ffp-contract=off`) against exact `float64` 15-axis SAT across normal, grazing, high-aspect thin-slab, and far-from-origin (`10,000 m`) OBB–OBB cases.
3. Locking the exact Build Slice 3 module layout, types, and `featureId: uint64` contact-manifold encoding to match Layer 0/1 conventions.
4. Recording the Cartograph registry/library search and finalizing the Cycle 11 widget extraction plan.

## 2. Dynamic AABB Tree Refinements (Box2D v3 / Catto 2025)

In `003-collision-and-broadphase.md` §2 we planned Catto's GDC 2019 branch-and-bound priority-queue SAH insertion. In his March 2025 Box2D v3 write-up (*Dynamic Tree Improvements*), Catto notes that incremental insertion is already greedy, so exhaustive priority-queue search is unnecessary; a **single-descent greedy SAH heuristic** with optimistic lower-bound clamping achieves strong tree quality in strictly `O(log N)` time with zero heap allocations:

- Let `D` be the new leaf with `areaD = surfaceArea(D)`, and let `inheritedCost` start at `0`.
- At internal node `S` with children `C1, C2`:
  - `directCost = surfaceArea(merge(D, S))`
  - `costS = directCost + inheritedCost` (cost of making `D` a sibling of `S`)
  - `nextInherited = inheritedCost + directCost - surfaceArea(S)`
  - For each child `Ci` (`i ∈ {1, 2}`):
    - `directCosti = surfaceArea(merge(Ci, D))`
    - If `Ci` is a leaf: `costi = directCosti + nextInherited`
    - If `Ci` is internal: `costi = nextInherited + directCosti + min(T(0), areaD - surfaceArea(Ci))`
  - If `costS < cost1 and costS < cost2`: stop and make `D` a sibling of `S`.
  - Otherwise descend into the cheaper child (`C1` if `cost1 <= cost2` else `C2`, deterministic tie-break).
- **Local SAH rotations on upward refit:** While walking ancestors back to root after `insert` or `remove`, test the 4 local grandchild-swap rotations (swapping `C1`'s children with `C2`, and `C2`'s children with `C1`) and apply the rotation that strictly minimizes `surfaceArea(child)`, updating bounds bottom-up.
- **Fat AABBs & displacement lookahead:** Expand leaf bounds by `fatMargin` (configurable, default `T(0.1)`) plus asymmetric velocity/displacement lookahead `displacementMultiplier * displacement` (default `T(2)`): negative components extend `min`, positive components extend `max`.
- **Contiguous free-list pool & iterative queries:** Store `nodes: seq[BvhNode[T]]` with `NullNode = -1'i32`, `freeList: int32`, and `root: int32`. All `queryAabb`, `queryRaycast`, and `queryPairs` traversals use an explicit `seq[int32]` stack (no recursion). `queryPairs` queries each active leaf `pA` with `proxyB > pA` filtering, canonicalizes `BodyPair(a: min(idA, idB), b: max(idA, idB))`, and sorts `outPairs` lexicographically by `(a, b)` for strict determinism.

## 3. Empirical Study: EPA `float64` Polytope Promotion & Local-Origin Shifting

To test whether EPA should promote internal polytope math to `float64` when `T = float32`, we benchmarked four EPA configurations in **Nim 2.4.4 (`--mm:arc -d:release --passC:-ffp-contract=off`, GCC 14.2.0)** against exact `float64` 15-axis SAT across 4 OBB–OBB scenarios (`N = 200` pairs each, deterministic seed `42`):

| Scenario (`N = 200`) | Mode | Conv / MaxIt / Degen | Mean depth err (m) | Max depth err (m) | Time (ns/query) |
|---|---|---:|---:|---:|---:|
| **1. Standard near origin** | `f32`, world coords | 200 / 0 / 0 | `1.052e-07` | `9.836e-07` | 2079 |
| | `f32`, local origin | 200 / 0 / 0 | `1.052e-07` | `9.836e-07` | 1996 |
| | `f64`, world coords | 200 / 0 / 0 | `7.049e-08` | `9.921e-07` | 2419 |
| | **`f64`, local origin** | **200 / 0 / 0** | **`7.049e-08`** | **`9.921e-07`** | **2257** |
| **2. Grazing / shallow (`1e-4..5e-4 m`)** | `f32`, world coords | 200 / 0 / 0 | `6.002e-08` | `2.843e-07` | 592 |
| | `f32`, local origin | 200 / 0 / 0 | `6.002e-08` | `2.843e-07` | 520 |
| | `f64`, world coords | 200 / 0 / 0 | `2.666e-08` | `1.440e-07` | 561 |
| | **`f64`, local origin** | **200 / 0 / 0** | **`2.666e-08`** | **`1.440e-07`** | **558** |
| **3. High-aspect thin slabs (`10 × 0.01 × 10 m`)** | `f32`, world coords | 200 / 0 / 0 | `6.418e-06` | `2.838e-04` | 1709 |
| | `f32`, local origin | 200 / 0 / 0 | `6.418e-06` | `2.838e-04` | 1559 |
| | `f64`, world coords | 200 / 0 / 0 | `3.615e-07` | `4.357e-06` | 1932 |
| | **`f64`, local origin** | **200 / 0 / 0** | **`3.615e-07`** | **`4.357e-06`** | **1804** |
| **4. Far from origin (`10,000 m`, `f32`)** | `f32`, world coords | 200 / 0 / 0 | `4.786e-04` | `1.450e-03` | 2064 |
| | `f32`, local origin | 200 / 0 / 0 | `9.889e-08` | `8.132e-07` | 1972 |
| | `f64`, world coords | 200 / 0 / 0 | `4.786e-04` | `1.450e-03` | 2218 |
| | **`f64`, local origin** | **200 / 0 / 0** | **`7.065e-08`** | **`9.727e-07`** | **2293** |

### Key findings & mandatory design rules
1. **Local-origin shifting is mandatory (6,774× accuracy gain at `10,000 m`).** Promoting EPA to `float64` *without* shifting `B` relative to `centerA` still suffers `4.786e-04 m` mean error because `float32` support points lose bits when adding `10,000.0` before subtraction. Shifting support evaluation into `A`'s local-origin frame restores full `7.065e-08 m` accuracy with zero speed penalty.
2. **`float64` polytope promotion wins 17.8× mean / 65.1× max accuracy on thin slabs for only +7–16% time (~200–300 ns/query).** Because EPA only runs on deep penetrations that miss both analytic fast-paths and the GJK convex-radius margin step, always running EPA's internal polytope (`EpaFace`, cross products, horizon visibility) in `float64` is an unambiguous win.
3. **Classic EPA pitfall caught during prototyping:** Never flip a newly stitched horizon face's normal via `if dot(n, v0) < 0: n = -n`. When the initial simplex barely misses the origin (or during grazing contacts), flipping `d < 0` turns faces inward and corrupts the hull (observed `maxErr = 1.82 m` and `degen = 5..14` in our first prototype). Instead:
   - Seed EPA strictly from GJK's origin-containing simplex (inflating 1/2/3-point simplices along orthogonal axes to a non-degenerate tetrahedron).
   - Orient the 4 initial tetrahedron faces outward relative to the interior centroid `(v0+v1+v2+v3)/4`.
   - Preserve strict CCW horizon edge winding `(u, v, w)` in `makeFaceCCW` without flipping normals.
   - With those three rules, convergence jumped to **800 / 800 (100%)** with `0` degeneracies and `0` max-iteration timeouts.

## 4. Finalized Build Slice 3 Module Layout & API Spec

All modules live under `src/nim_physics/collision/` and are re-exported from `src/nim_physics.nim`. They depend only on `nim_physics/math/[scalar, vec3, mat3, quat, transform, aabb]` and `std/[algorithm, math, fenv]` (Layer 0 + stdlib only).

### 4.1 `src/nim_physics/collision/shapes.nim`
- `ShapeKind* = enum skSphere, skBox, skCapsule, skConvexHull`
- `ConvexShape*[T: SomeFloat]`: variant object holding:
  - `skSphere`: `radius*: T`
  - `skBox`: `halfExtents*: Vec3[T]`
  - `skCapsule`: `halfHeight*: T`, `radius*: T` (segment along local Y axis: `(0, ±halfHeight, 0)`)
  - `skConvexHull`: `vertices*: seq[Vec3[T]]`
  - `convexRadius*: T` (optional core-shape margin for two-stage GJK/EPA)
- Constructors: `sphereShape`, `boxShape`, `capsuleShape`, `convexHullShape`
- `supportLocal*[T](shape: ConvexShape[T]; dir: Vec3[T]): Vec3[T]`
- `supportWorld*[T](shape: ConvexShape[T]; xf: Transform[T]; dir: Vec3[T]; origin = zeroVec3[T]()): Vec3[T]` (supports local-origin shifting via `origin`)
- `computeAabb*[T](shape: ConvexShape[T]; xf: Transform[T]): Aabb[T]`

### 4.2 `src/nim_physics/collision/broadphase.nim`
- `ProxyId* = distinct int32` (with `==`, `<`, `$`), `NullProxy* = ProxyId(-1'i32)`
- `BodyPair* = object a*, b*: int32` (invariant: `a < b`)
- `RaycastHit*[T: SomeFloat] = object userId*: int32; fraction*: T`
- `DynamicBvh*[T: SomeFloat]`: contiguous `seq[BvhNode[T]]` free-list pool
- Procedures:
  - `initDynamicBvh*[T](initialCapacity = 64; fatMargin = T(0.1); displacementMultiplier = T(2)): DynamicBvh[T]`
  - `insert*[T](tree: var DynamicBvh[T]; userId: int32; bounds: Aabb[T]): ProxyId`
  - `remove*[T](tree: var DynamicBvh[T]; proxy: ProxyId)`
  - `update*[T](tree: var DynamicBvh[T]; proxy: ProxyId; bounds: Aabb[T]; displacement = zeroVec3[T]()): bool` (returns `true` if re-inserted)
  - `fatBounds*[T](tree: DynamicBvh[T]; proxy: ProxyId): Aabb[T]`
  - `totalInternalSurfaceArea*[T](tree: DynamicBvh[T]): T` (for SAH quality invariant C-2)
  - `queryAabb*[T](tree: DynamicBvh[T]; bounds: Aabb[T]; outIds: var seq[int32])`
  - `queryPairs*[T](tree: DynamicBvh[T]; outPairs: var seq[BodyPair])` (canonical `a < b`, sorted)

### 4.3 `src/nim_physics/collision/manifold.nim`
- `ContactPoint*[T: SomeFloat]`: `worldA*, worldB*, localA*, localB*: Vec3[T]`, `penetration*: T`, `featureId*: uint64`, `normalImpulse*, tangentImpulse1*, tangentImpulse2*: T`
- `ContactManifold*[T: SomeFloat]`: `normal*: Vec3[T]` (unit vector from A to B), `points*: array[4, ContactPoint[T]]`, `count*: int`
- `ClipVertex*[T: SomeFloat]`: `point*: Vec3[T]`, `featureId*: uint64` (packs `refFace: uint8`, `incFace: uint8`, `inEdge: uint8`, `outEdge: uint8` for deterministic warm-start matching)
- `clipPolygonAgainstPlane*[T](poly: openArray[ClipVertex[T]]; planeNormal: Vec3[T]; planeOffset: T; clipEdgeId: uint8): seq[ClipVertex[T]]`
- `clipFacesToManifold*[T](refVerts: openArray[Vec3[T]]; incVerts: openArray[Vec3[T]]; refNormal: Vec3[T]; xfA, xfB: Transform[T]; refFaceId, incFaceId: uint8; maxDist = T(0)): ContactManifold[T]`
- `reduceManifoldTo4*[T](pts: openArray[Vec3[T]]; depths: openArray[T]; normal: Vec3[T]): seq[int]` (deepest point `p0`, farthest `p1`, max-triangle-area `p2`, max-quad-area `p3`)

### 4.4 `src/nim_physics/collision/gjk_epa.nim`
- `SupportFn*[T] = proc (dir: Vec3[T]): Vec3[T] {.closure.}`
- `GjkSimplexVertex*[T: SomeFloat] = object p*, pA*, pB*: Vec3[T]` (tracks witness points on A and B for exact barycentric closest-point reconstruction!)
- `GjkResult*[T: SomeFloat]`: `intersecting*: bool`, `distance*: T`, `pointA*, pointB*, normal*: Vec3[T]`, `simplex*: array[4, GjkSimplexVertex[T]]`, `simplexCount*: int`, `iterations*: int`
- `EpaStatus* = enum esConverged, esMaxIterations, esDegenerate`
- `EpaResult*[T: SomeFloat]`: `status*: EpaStatus`, `normal*: Vec3[T]`, `depth*: T`, `pointA*, pointB*: Vec3[T]`, `iterations*: int`
- `gjkClosestPoints*[T](suppA, suppB: SupportFn[T]; initDir: Vec3[T]; relTol = T(0); absTol = T(0); maxIter = 64): GjkResult[T]` (auto-defaults tolerances to `sqrt(eps(T)) * 10` and `sqrt(eps(T))` when `<= 0`; strict monotonicity guard on `vLenSq`)
- `epaPenetration*[T](suppA, suppB: SupportFn[T]; gjk: GjkResult[T]; tol = T(0); maxIter = 64): EpaResult[T]` (internally promotes polytope faces and horizon math to `float64`, reconstructs witness points via barycentric coordinates on the closest EPA face)
- `gjkEpaConvexMargin*[T](shapeA: ConvexShape[T]; xfA: Transform[T]; shapeB: ConvexShape[T]; xfB: Transform[T]; maxIter = 64): tuple[hit: bool, usedEpa: bool, normal: Vec3[T], depth: T, pointA, pointB: Vec3[T], status: EpaStatus]` (Jolt two-stage convex-radius query with automatic local-origin shift at `xfA.translation`)

### 4.5 `src/nim_physics/collision/analytic.nim`
- Exact fast-paths returning `ContactManifold[T]` (with `count == 0` when separated):
  - `collideSphereSphere*[T]`
  - `collideSphereCapsule*[T]`
  - `collideCapsuleCapsule*[T]` (exact segment–segment closest points, parallel-segment safe)
  - `collideSphereBox*[T]` (exact outside clamping + inside-box minimum-face-axis escape)
  - `collideBoxBox*[T]` (15-axis SAT with Gregorius GDC 2015 face-over-edge bias `0.95 * sepFace + tol`, Sutherland–Hodgman face clipping for face contacts, closest edge–edge points for cross-axis contacts, and 4-point reduction)
- Unified dispatcher: `collideShapes*[T](a: ConvexShape[T]; xfA: Transform[T]; b: ConvexShape[T]; xfB: Transform[T]): ContactManifold[T]` (analytic fast-paths first, GJK+EPA fallback for general convex pairs).

## 5. Calibrated Numerical Invariant Test Plan (`tests/test_collision.nim`)

Run for both `T = float32` and `T = float64`, under `--mm:arc` and `--mm:orc`, plus Debug/Release/`-march=native` bitwise equality via `StateHasher`:

| ID | Invariant | `float32` tolerance | `float64` tolerance |
|---|---|---:|---:|
| **C-1** | Dynamic BVH completeness vs brute-force O(N²) (200 moving AABBs × 50 steps, teleports, removals) | 0 false negatives; exact tight-AABB match | 0 false negatives; exact tight-AABB match |
| **C-2** | Dynamic BVH SAH quality & determinism | `SAH_after_rotations <= SAH_unbalanced`; bitwise-identical pair hash | same |
| **C-3** | Analytic vs GJK distance (100 random separated/touching poses: Sphere–Sphere, Sphere–Box, Capsule–Capsule, Box–Box) | `abs(d_gjk - d_ana) <= 2e-3` & `|pA-pB| ≈ d` | `<= 1e-7` |
| **C-4** | GJK–EPA depth & normal vs analytic SAT (50 random overlapping Sphere–Sphere & Box–Box, plus thin slabs & `10,000 m` offset) | `abs(depth - d_sat) <= 5e-4`; translating B by `normal * depth` separates to `d <= 2e-3` | `<= 1e-6` / `<= 1e-6` |
| **C-5** | Two-stage convex-radius fast-path (boxes with margin `r = 0.05` overlapping by `0.5 * r`) | `hit == true` and `usedEpa == false`; depth error `<= 5e-4` | `<= 1e-7` |
| **C-6** | Degenerate & extreme-scale robustness (coincident centers, grazing `1e-4`, parallel capsules, `1e-3` and `1e3` scales) | 0 `NaN`, `iters <= maxIter`, `|normal| ≈ 1 ± 1e-4` | `± 1e-10` |
| **C-7** | Face clipping & 4-point manifold reduction (aligned & 45°-rotated box stack; 8-vertex octagon → 4 points) | 4 symmetric corner contacts; reduced set includes deepest point & max area | same |
| **C-8** | Symmetry invariant `(A, B) -> (B, A)` | `abs(dAB - dBA) <= 2e-3`, `dot(nAB, nBA) <= -0.999` (non-symmetric ties) | `<= 1e-7`, `<= -1 + 1e-10` |
| **C-9** | Bitwise determinism (BVH pairs + GJK/EPA + SAT manifolds hashed via `StateHasher`) | `0` bit diff across repeated runs & Debug/Release/`-march=native` | `0` bit diff |

## 6. Cartograph Search, Reuse & Extraction Plan

- **Live search performed (Cycle 10):**
  - `.cartograph/departments/`: contains only `woodworking` (no physics/collision department).
  - `.cartograph/library/`: contains `modeling` widgets and 5 `universal` Nim widgets from Slices 1–2 (`universal-aabb3d-nim`, `universal-quat3d-nim`, `universal-fp-state-hash-nim`, `universal-symplectic-integrators-nim`, `universal-rigid-rotation-nim`).
  - **Result:** `universal-aabb3d-nim` matches our Layer 0 `math/aabb.nim` (already installed in `cg/universal_aabb3d_nim`). **No BVH, GJK/EPA, or contact-manifold widgets exist** in the registry/library yet.
- **Cycle 11 (Build Slice 3) extraction targets** (self-contained, generic `T: SomeFloat`, zero cross-widget imports, zero project-specific names, validated with `cartograph validate` before `cartograph checkin`):
  1. `universal-dynamic-bvh3d-nim` — 3D Dynamic AABB Tree with Catto 2025 greedy SAH insertion, local SAH rotations, fat AABBs with displacement lookahead, AABB query, and deterministic canonical overlap pairs.
  2. `universal-gjk-epa3d-nim` — 3D GJK closest-points + `float64`-promoted EPA penetration depth with witness-point reconstruction and strict monotonicity/winding guards.
  3. `universal-contact-manifold3d-nim` (stretch if clean & concise) — Sutherland–Hodgman 3D face clipping + 4-point maximal-area manifold reduction.

## 7. Build Slice 3 Execution Checklist (Cycle 11)

1. Re-check `.cartograph/library/` before coding.
2. Implement `src/nim_physics/collision/{shapes,broadphase,manifold,gjk_epa,analytic}.nim` and re-export from `src/nim_physics.nim`.
3. Implement `tests/test_collision.nim` covering C-1..C-9 for `float32` and `float64`.
4. Verify `nimble test` passes under default (`--mm:arc`), `--mm:orc`, and `-d:release` (with `config.nims` `-ffp-contract=off`), and verify Debug vs Release bitwise `StateHasher` equality.
5. Extract `universal-dynamic-bvh3d-nim` and `universal-gjk-epa3d-nim` (and `universal-contact-manifold3d-nim` if time permits), run `cartograph validate`, and `cartograph checkin` only on passing validation.
6. Write `vault/012-slice3-build-results.md`, update `INDEX.md`, `ARCHITECTURE.md`, `OPEN_QUESTIONS.md`, and increment `cycle` + `builds_completed` in `CYCLE_STATE.json`.

## 8. References

- E. Catto, "Dynamic Tree Improvements", Box2D Blog (March 21, 2025) — https://box2d.org/posts/2025/03/dynamic-tree-improvements/
- E. Catto, "Dynamic Bounding Volume Hierarchies", GDC 2019 — https://box2d.org/files/ErinCatto_DynamicBVH_GDC2019.pdf
- J. Rouwe, Jolt Physics `EPAPenetrationDepth` Class Reference — https://jrouwe.github.io/JoltPhysics/class_e_p_a_penetration_depth.html
- D. Gregorius, "Robust Contact Creation for Physics Simulations", GDC 2015 — https://steamcdn-a.akamaihd.net/apps/valve/2015/DirkGregorius_Contacts.pdf
- G. van den Bergen, "Proximity Queries and Penetration Depth Computation on 3D Game Objects", GDC 2001 — https://graphics.stanford.edu/courses/cs468-01-fall/Papers/van-den-bergen.pdf
