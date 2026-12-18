# Note 034 — HeightField O(1) Midphase, Convex–Triangle Narrowphase, Multi-Triangle Manifold Clustering & Ragdoll Alloc Audit

**Cycle:** 33 (Slot 1 — Research, synthesis & vault building)  
**Target:** Build Slice 9 (Layer 2 Static Terrain & Mesh Collision + Residual Zero-Alloc Polish)  
**Prototype:** `vault/prototypes/proto_heightfield_and_convex_tri.nim` (Nim 2.4.4, `-d:release --mm:arc -d:nimAllocStats`)

---

## 1. HeightField[T] O(1) Grid-Cell Midphase, 2D DDA Raycast & Analytical Active Edges

A regular heightfield of `cols × rows` samples (`(cols-1) × (rows-1)` quads, `2*(cols-1)*(rows-1)` CCW upward-`+Y` triangles) eliminates tree storage and traversal completely:

- **Quad diagonal convention:** Cell `(ix, iz)` splits along `(p00, p11)`:
  - Tri 0: `(p00, p01, p11)` — edges: West (`e0`), South (`e1`), Diagonal (`e2`).
  - Tri 1: `(p00, p11, p10)` — edges: Diagonal (`e0`), East (`e1`), North (`e2`).
  - Both triangles satisfy `cross(v1 - v0, v2 - v0).y = +cellSizeX * cellSizeZ > 0`.
- **O(1) AABB Overlap Query:** Clamp query `[min.x..max.x] × [min.z..max.z]` directly into `[ix0..ix1] × [iz0..iz1]`, reject cells outside `[cMinY, cMaxY]` (4 corner height comparisons), then emit only triangles whose per-triangle Y span overlaps `[box.min.y, box.max.y]`.
- **2D Amanatides–Woo (1987) Grid DDA + Woop–Benthin–Wald (2013) Ray–Triangle:**
  - Clip ray to global heightfield AABB via Ize (2013) padded ray–AABB (`[tEnter, tExit]`).
  - Vertical ray fast-path (`dir.x == 0 and dir.z == 0`): `O(1)` single-cell 2-triangle test.
  - Strictly increasing `t` cell march with per-cell Y-interval rejection `[y(tCurr), y(min(tNext, bestT))]` against `[cMinY, cMaxY]` and immediate early exit once `hit and bestT <= tNext + eps`.
  - Corner-tie watertightness: on exact `tMaxX == tMaxZ`, advance `ix` only (next iteration advances `iz`) so diagonal corner rays never skip an adjacent cell.
- **Analytical On-the-Fly Active Edges (0 bytes/tri storage):**
  - Every triangle's 3 neighbors are known in `O(1)` from `(ix, iz, subTri)` (same-cell diagonal + 4 cardinal neighbors; grid boundaries are active).
  - Applying Jolt `ActiveEdges::IsEdgeActive(n1, n2, edgeDir, cosThreshold)` on the fly produces **100.00% bit-exact parity** with the full `TriMesh` edge-hash-map precomputation:
    - **Measured on 64×64 ridged terrain (7,938 tris):** `0 / 7,938` mismatches in both `float32` and `float64` (`3,256` active edges, `20,558` inactive edges — **86.3%** of edges suppressed on smooth ridged terrain).

### Empirical Benchmark: `HeightField[T]` vs Binned-SAH `StaticBvh[T]` (`TriMesh`)

Procedural ridged terrain (`cellSize = 1.0 m`, 2,000 random AABB queries + 2,000 random cross-terrain rays, Nim 2.4.4 `-d:release --mm:arc`):

| Grid (Tris) | Precision | Mem HF vs BVH | AABB HF vs BVH | AABB Parity | Ray DDA vs BVH | Ray Mismatches |
|---|---:|---:|---:|:---:|---:|:---:|
| 64×64 (7,938) | `float32` | **2.06** vs 40.7 B/tri (**19.7×**) | **249.1** vs 791.0 ns (**3.18×**) | 100% | **299.0** vs 671.9 ns (**2.25×**) | 0 / 500 |
| 128×128 (32,258) | `float32` | **2.03** vs 38.8 B/tri (**19.1×**) | **234.1** vs 851.8 ns (**3.64×**) | 100% | **390.2** vs 895.1 ns (**2.29×**) | 0 / 500 |
| 256×256 (130,050) | `float32` | **2.02** vs 38.7 B/tri (**19.2×**) | **266.9** vs 1842.5 ns (**6.90×**) | 100% | **621.6** vs 1390.1 ns (**2.24×**) | 0 / 500 |
| 64×64 (7,938) | `float64` | **4.13** vs 60.6 B/tri (**14.7×**) | **216.4** vs 770.8 ns (**3.56×**) | 100% | **330.8** vs 735.2 ns (**2.22×**) | 0 / 500 |
| 128×128 (32,258) | `float64` | **4.06** vs 57.4 B/tri (**14.1×**) | **233.3** vs 1008.6 ns (**4.32×**) | 100% | **441.5** vs 986.1 ns (**2.23×**) | 0 / 500 |
| 256×256 (130,050) | `float64` | **4.03** vs 57.2 B/tri (**14.2×**) | **275.3** vs 2171.2 ns (**7.89×**) | 100% | **558.7** vs 1521.9 ns (**2.72×**) | 0 / 500 |

- **Seam watertightness (2,523 rays aimed directly at vertical grid edges, horizontal grid edges, and cell diagonals):** **`0 / 2,523` misses** in both `float32` and `float64`.
- **Conclusion:** Dedicated `HeightField[T]` is strictly superior to triangulating terrain into `StaticBvh` across every axis (14×–19.7× less RAM, 3.18×–7.89× faster `O(1)` AABB queries, 2.22×–2.72× faster raycasts, 0 B/tri active edges, 0 heap allocs).

---

## 2. ConvexShape[T] vs Triangle Narrowphase & Multi-Triangle Manifold Clustering

### Per-Shape Narrowphase Strategy
1. **`skSphere` vs Triangle (Analytic):** Ericson (2004) §5.1.5 Voronoi region closest point (`trFace`, `trEdge0..2`, `trVert0..2`), one-sided backface rejection (`dot(rawN, triNorm) >= 0`), and `ActiveEdges` normal fix.
2. **`skCapsule` vs Triangle (Analytic + Parallel 2-Point Clip):**
   - Closest point between segment `(pA, pB)` and triangle (endpoints vs tri via §5.1.5, segment vs 3 edges via §5.1.9, plus interior plane-pierce check).
   - When the capsule axis is nearly perpendicular to the contact normal (`|dot(axisDir, fixedN)| < 0.1`), clip segment `[pA, pB]` against the 3 inward triangle edge planes to emit **2 contact points** (`pen0 = 0.0500, pen1 = 0.0500` verified in prototype), preventing single-point rocking on flat terrain.
3. **`skBox` vs Triangle — SAT + Sutherland–Hodgman Clipping vs GJK+EPA:**
   - 13-axis SAT in box-local space (1 tri face + 3 box faces + 9 edge-edge cross products with face-priority bias) + `ActiveEdges` normal fix + incident box-face clipping against the 3 triangle edge planes using existing zero-alloc `clipPolygonAgainstPlaneInto` from `universal-contact-manifold3d-nim`.
   - **Empirical comparison (50,000 calls, Nim 2.4.4 `-d:release --mm:arc`):**
     - **SAT+Clip:** **`333.8 ns/call`** (`f32`) / **`353.0 ns/call`** (`f64`), directly producing **5.0 clipped face contacts/call** with **0 allocs**.
     - **GJK+EPA (`gjkEpaConvexMargin`):** **`980.1 ns/call`** (`f32`) / **`955.9 ns/call`** (`f64`) (**2.71×–2.94× slower**), returning only **1.0 point/call**.
   - **Decision:** Use analytic **SAT+Clip** for `skBox` vs Triangle; use **`gjkEpaConvexMargin`** (reusing `universal-gjk-epa3d-nim` v1.1.0) + best-face clipping for general `skConvexHull` vs Triangle.

### Multi-Triangle Normal-Clustered 4-Point Manifold Reduction
When a convex body overlaps multiple static triangles, emitting one manifold per triangle bloats the solver and destabilizes warm-starting across seams, while naively merging all contacts averages distinct wall normals in corners/troughs.

- **Algorithm (`clusterAndReduceTriContacts`, 100% stack-allocated):**
  1. Group raw triangle contacts into up to `MaxClusters = 8` normal clusters using `dot(c.normal, clusterNormal) >= cos(15°) ≈ 0.9659`.
  2. Within each cluster, deduplicate points closer than `2 mm` (keeping the deepest penetration).
  3. Reduce any cluster with `> 4` points to `<= 4` maximal-area points via existing zero-alloc `reduceManifoldTo4Into` (`universal-contact-manifold3d-nim`).
- **Empirical Verification (`float32` & `float64`):**
  - **1 m rotated box resting across 32 flat floor triangles:** `64` raw contacts -> **`1` cluster, `4` corner points**, `normal = (0.000, -1.000, 0.000)`.
  - **1 m box wedged in 90° V-trough (4 triangles across 2 walls):** `8` raw contacts -> **`2` distinct clusters**, `(4, 4)` points, `dot(n0, n1) = 0.0000`.
- **Allocation Audit (1,000 calls each under `-d:nimAllocStats`):**
  - `Sphere=0`, `Capsule=0`, `BoxSAT=0`, `Cluster=0`, `HfAabb=0`, `HfRay=0` in both `float32` and `float64`.

---

## 3. Audit of `rigid_ragdolls_8x6` Residual `0.60 allocs/step`

Diagnosed under `-d:release --mm:arc -d:nimAllocStats`:

- **Root Cause 1 (Observed `0.60 allocs/step` in `nimble bench_allocs`):**
  - `deallocs = 0` on every frame across `T = 1, 4, 8`.
  - In `buildMultiIslandRagdolls(8, 6)`, the lowest link starts at `y = 1.25 m` (`halfExtent.y = 0.45 m`), hitting the ground at `t = sqrt(2 * 0.80 / 9.81) = 0.404 s ≈ 24.2 frames`.
  - `nimble bench_allocs` uses `warmup = 5, frames = 20`: the first ground impact occurs at measured frame 19 (`5 + 19 = 24`), triggering **12 one-time geometric `seq` capacity growths** (`12 / 20 = 0.60 allocs/step`!) across `WorldScratch` (`contacts`, `narrowManifolds`, `narrowContacts`, `narrowValid`, `islandEdges`, `colorEdges`, `islandContacts[isl]`, `bpThreadPairs[tid]`) and `ContactCache` (`curr`, `prev`), plus 2 more growths at frames 47 & 50 (`warmup=10, frames=60 -> 14/60 = 0.233`; `warmup=60 -> 2/60 = 0.033`).
- **Root Cause 2 (Latent ARC Hazard Found by Static Audit):**
  - `islands.nim:127` (`res.members.setLen(res.islandCount)`) and `world.nim:1325–1327` (`islandContacts.setLen(nIsl)`, `islandJoints.setLen(nIsl)`) shrink `seq[seq[int32]]` whenever `islandCount` drops (e.g., two ragdolls colliding and merging islands). Under Nim ARC, shrinking frees the dropped inner `seq` buffers, forcing fresh heap allocations when `islandCount` rises again.
- **Exact Build Slice 9 Fix (eliminates both):**
  1. Pre-reserve `WorldScratch` and `ContactCache` capacities in `initWorld` proportional to `initialBodyCap` (`4 * initialBodyCap` for pair/contact/edge buffers, `initialBodyCap` for color buckets).
  2. Never shrink `seq[seq[int32]]` (`islands.members`, `scratch.islandContacts`, `scratch.islandJoints`): only grow monotonically (`if len < nIsl: setLen(nIsl)`) and clear `0 ..< nIsl` with `setLen(0)`.

---

## 4. Cartograph Reuse & Extraction Plan

Searched `.cartograph/library/` via `rg -L -i "heightfield|terrain|trimesh|triangle|dda|manifold|capsule|bvh"` and checked `.cartograph/departments/` (no physics department exists).

- **Existing Widgets to Reuse in Build Slice 9:**
  - `universal-contact-manifold3d-nim` v1.0.0 — `clipPolygonAgainstPlaneInto`, `reduceManifoldTo4Into`, `packFeatureId` (directly drives Box–Triangle SAT+Clip and multi-triangle manifold clustering).
  - `universal-gjk-epa3d-nim` v1.1.0 — `gjkEpaConvexMargin` & stack-buffered `epaPenetration` (drives `skConvexHull` vs Triangle narrowphase).
  - `universal-aabb3d-nim` — `Aabb` bounds and overlap checks.
- **New Widgets Confirmed Absent & Planned for Extraction in Build Slice 9 (Cycle 35):**
  1. `universal-static-bvh3d-nim` — binned-SAH flat static BVH + Woop (2013) watertight ray–triangle + Jolt `ActiveEdges` precomputation.
  2. `universal-heightfield3d-nim` — generic `T: SomeFloat` `HeightField` with `O(1)` AABB query, Amanatides–Woo (1987) 2D DDA + Woop (2013) watertight raycast, and `O(1)` analytical active edges.

---

## 5. Next Step (Cycle 34, Slot 2 — Build Slice 9 Pre-Flight Spec)

Finalize exact module APIs, `PhysicsWorld` static-terrain integration (how static `TriMesh` / `HeightField` bodies plug into `DynamicBvh` broadphase + multi-manifold narrowphase + `ContactCache` keying with `triClusterId`), numerical invariant test gates (`S9-1..S9-8`), and the `cloth_swept_ccd_par` benchmark addition.

---

## 6. References
- Amanatides, J., & Woo, A. (1987). *A Fast Voxel Traversal Algorithm for Ray Tracing.* Eurographics '87.
- Woop, S., Benthin, C., & Wald, I. (2013). *Watertight Ray/Triangle Intersection.* JCGT 2(1), 65–82.
- Ize, T. (2013). *Robust BVH Ray Traversal.* JCGT 2(2), 22–27.
- Ericson, C. (2004). *Real-Time Collision Detection.* Morgan Kaufmann (§5.1.5 Closest Point on Triangle, §5.1.9 Closest Points of Two Line Segments).
- Rouwe, J. (2021–2024). *Jolt Physics* (`HeightFieldShape.cpp`, `ActiveEdges.h`, `CollideCapsuleVsTriangles`, `ContactManifold`).
- Terdiman, P. (2013). *Contact Generation for Meshes.* CoderCorner.
