# Note 033 — Static Triangle-Mesh Midphase (Binned-SAH Flat BVH), Watertight Ray–Triangle, and Active-Edge Ghost-Collision Mitigation

*Cycle 32 / Slot 0 (2026-12-18). Research foundation for Build Slice 9 (Static Terrain: Triangle Mesh & Heightfield Collisions).*

---

## 1. Motivation & Problem Statement

Through Build Slice 8 (Cycle 31), `nim-physics` supports four convex collision primitives (`skSphere`, `skBox`, `skCapsule`, `skConvexHull`). Arbitrary static 3D environments — terrains, curved ramps, architectural geometry, CAD meshes, and robotics testbeds — require static triangle meshes (`TriMesh[T]`) and heightfields (`HeightField[T]`).

Three classic engineering traps determine whether a triangle-mesh midphase is production-grade or unusable:

1. **Midphase layout & cache locality:** Inserting 20k–50k static triangles into a dynamic BVH (`DynamicBvh3D`) wastes memory on fat AABBs, parent pointers, heights, and scattered heap nodes, and degrades AABB-overlap / raycast cache locality.
2. **Ray–triangle seam leaks:** Standard Möller–Trumbore (1997) ray–triangle intersection suffers floating-point rounding cracks along shared interior edges, allowing rays aimed at a watertight mesh to pass straight through seams.
3. **Ghost collisions (internal-edge snagging):** A rigid body sliding smoothly across a flat or gently sloped triangulated mesh can hit an interior shared edge, generating a tilted edge normal that causes spurious vertical bounces, horizontal deceleration, or angular kicks.

---

## 2. Cartograph Registry Search

Searched `.cartograph/library/` (all domains, including `widget.json` manifests) and `.cartograph/departments/`:
- **Departments:** No physics/mesh department exists in `.cartograph/departments/`.
- **Existing widgets checked:**
  - `universal-dynamic-bvh3d-nim` (v1.1.0, installed in `cg/`): Incremental dynamic AABB tree for moving broadphase proxies. Benchmarked directly against our binned-SAH flat static BVH in §3.
  - `universal-aabb3d-nim`, `universal-gjk-epa3d-nim` (v1.1.0), `universal-contact-manifold3d-nim`: Reusable for triangle AABBs, convex–triangle GJK/EPA, and manifold reduction.
  - **Missing widgets (extraction candidates for Build Slice 9):**
    1. `universal-static-bvh3d-nim` — Generic binned-SAH flat static BVH (`32 B` f32 / `56 B` f64 nodes, 0-alloc fixed-stack AABB overlap & ordered watertight raycast).
    2. `universal-tri-mesh-active-edges-nim` — Deterministic `O(E log E)` active-edge bitmask builder + Jolt `FixNormal` + Terdiman/Jolt face-priority internal-edge voiding filter.
    3. `universal-heightfield3d-nim` — `O(1)` grid-cell heightfield midphase + DDA raycast (to be researched in Cycle 33).

---

## 3. Experiment 1: Flat Binned-SAH Static BVH vs `DynamicBvh3D`

### Design (Wald 2007)
- **Node layout (`FlatBvhNode[T]`):** `bounds: Aabb[T]`, `leftFirst: int32`, `triCount: int32`.
  - Sibling children are allocated contiguously (`leftIdx`, `leftIdx + 1`), eliminating the right-child pointer and parent pointer.
  - Exact node size: **`32 bytes`** in `float32` (2 nodes per 64-byte cache line), **`56 bytes`** in `float64`.
- **Build:** Iterative top-down binned SAH (`B = 12` bins across X/Y/Z centroid extent, `C_trav = 1`, `C_isect = 1`, `maxLeafTris = 4`), in-place Hoare partition of `triIndices: seq[int32]`.
- **Queries:** 0-alloc fixed stack (`array[64, int32]` for AABB overlap; ordered near-child-first `array[64, (int32, T)]` with Ize 2013 `1 + 2*gamma_3` watertight ray–AABB slab test for raycasts).

### Empirical Results (Nim 2.4.4, `-d:release --mm:arc`, Linux amd64)
Tested on undulating terrain grids against `DynamicBvh3D` configured apples-to-apples with `fatMargin = 0, displacementMultiplier = 0`. All 4 runs verified **100% exact hit-set equality** (`exact = true`) on 200 checked queries.

| Precision | Triangles | Static Mem (B/tri) | Build: StaticSAH vs DynBVH | Max / Avg Leaf Depth | AABB Query (10k): StaticSAH vs DynBVH | Speedup | StaticSAH + Woop Raycast (10k) |
|---|---:|---:|---:|---:|---:|---:|---:|
| `float32` | 2,048 | 40 KB (20.4) | 1.88 ms vs 1.70 ms | 10 / 9.1 | **205 ns/q** vs 483 ns/q | **2.35×** | 356 ns/ray (9.7 nodes, 3.8 tris) |
| `float32` | 20,000 | 468 KB (24.0) | 21.53 ms vs 18.62 ms | 14 / 12.7 | **363 ns/q** vs 840 ns/q | **2.32×** | 550 ns/ray (14.7 nodes, 3.9 tris) |
| `float32` | 49,928 | 1,159 KB (23.8) | 53.77 ms vs 47.30 ms | 15 / 14.1 | **370 ns/q** vs 1,162 ns/q | **3.14×** | 626 ns/ray (15.5 nodes, 3.6 tris) |
| `float64` | 20,000 | 762 KB (39.1) | 21.81 ms vs 18.35 ms | 14 / 12.7 | **384 ns/q** vs 857 ns/q | **2.23×** | 584 ns/ray (14.8 nodes, 3.9 tris) |

**Key takeaway:** For static meshes, a flat binned-SAH BVH is **2.23×–3.14× faster** on AABB overlap queries (with the gap widening at 50k tris due to L2/L3 cache residency of 32-byte sibling-packed nodes), uses only **20–24 B/tri** in `f32`, builds 50k tris in ~54 ms, and supports 0-alloc thread-safe read-only queries from any worker thread.

---

## 4. Experiment 2: Watertight Ray–Triangle Intersection (Woop 2013 vs Möller–Trumbore 1997)

### Design (Woop, Benthin & Wald, JCGT 2013)
1. Precompute once per ray (`WatertightRay[T]`): dominant direction axis `kz = argmax(|dx|, |dy|, |dz|)`, cyclic permutation `(kx, ky, kz)` with `swap(kx, ky)` if `dir[kz] < 0` (preserving winding), and shear constants `sx = dir[kx]/dir[kz]`, `sy = dir[ky]/dir[kz]`, `sz = 1/dir[kz]`.
2. Per triangle: translate vertices by `-orig`, apply identical shear to shared vertices, evaluate 2D edge functions `U = Cx*By - Cy*Bx`, `V = Ax*Cy - Ay*Cx`, `W = Bx*Ay - By*Ax`. Because shared edges use the exact same sheared vertex coordinates in both adjacent triangles, `U, V, W` have exact opposite signs up to zero.
3. In `float32`, if `U == 0 or V == 0 or W == 0`, fall back to `float64` edge-function evaluation (Woop 2013 §3.2).

### Empirical Results (100,000 rays aimed directly at shared interior diagonal edges)

| Precision | Möller–Trumbore (1997) Seam Misses | MT Time (ns/pair) | Woop–Benthin–Wald (2013) Seam Misses | Woop Time (ns/pair) |
|---|---:|---:|---:|---:|
| `float32` | **3,863 / 100,000 (3.86%)** | 27.7 ns | **0 / 100,000 (0.00%)** | **26.6 ns** |
| `float64` | **7,212 / 100,000 (7.21%)** | 31.1 ns | **0 / 100,000 (0.00%)** | **23.9 ns** (1.30× faster) |

**Decision:** Standardize on **Woop–Benthin–Wald (2013)** for all triangle raycasts in `nim-physics` and `universal-static-bvh3d-nim`. It is simultaneously **100% watertight (0 seam leaks)** and **faster** than Möller–Trumbore because the shear setup amortizes across all leaf triangles tested by a ray.

---

## 5. Experiment 3: Ghost-Collision / Internal-Edge Snagging Mitigation

### Reference Mechanisms Analyzed
1. **Jolt Physics `ActiveEdges` (Rouwe 2021, `Jolt/Physics/Collision/ActiveEdges.h`):**
   - Precompute a 3-bit mask `activeEdges: uint8` per triangle (bit 0 = `v0..v1`, bit 1 = `v1..v2`, bit 2 = `v2..v0`) via deterministic `O(E log E)` sorted edge matching (zero hash tables).
   - `IsEdgeActive(n1, n2, edgeDir, cosThreshold)`: boundary edges and back-to-back triangles (`dot(n1, n2) < -0.999848`) are active; concave edges (`dot(cross(n1, n2), edgeDir) < 0`) are **always inactive**; convex edges are active iff `dot(n1, n2) < cosThreshold` (default `cos(5°) ≈ 0.9961947`).
   - `FixNormal`: checks barycentric Voronoi region (`eps = 1e-4`) against `activeEdges`, guarded by a **movement-direction hint**: if the edge normal opposes `movementDir` *less* than `triNormal` (e.g., sliding horizontally along a floor and grazing a vertical concave wall crease), keep the edge normal rather than bouncing backwards off the wall normal.
2. **Terdiman (2013) / Jolt `InternalEdgeRemovingCollector` (Rouwe 2024, `Jolt/Physics/Collision/InternalEdgeRemovingCollector.h`):**
   - Post-collection filter over all triangle contacts for a single body–mesh pair.
   - Face contacts (`dot(triNormal, contactNormal) > cos(1°)`) are accepted immediately and **void** all 3 vertices of that triangle.
   - Remaining edge/vertex contacts are sorted by deepest penetration; if their closest feature (vertex or both endpoints of an edge) is already voided, the ghost contact is **discarded**.

### Empirical Results (`float32`, frictionless sphere sliding across triangulated meshes)

| Scenario | Mode | `max|vy|` (m/s) | `vx_end` (m/s) | `Δvx` (m/s) | Snag Hits / Total |
|---|---|---:|---:|---:|---:|
| **A.** Flat 20×4 floor (`r=0.5`, `vx=8`, 4 substeps, 2 s) | Raw | 0.056345 | 7.996886 | -0.003114 | 23 / 476 |
| | `ActiveEdges` | 0.040875 | 8.000034 | +0.000034 | **0 / 505** |
| | `ActiveEdges + Void` | 0.040875 | 8.000034 | +0.000034 | **0 / 505** |
| **B.** 10° ramp → **concave** crease → flat (`vx=6`) | Raw | — | 7.5654 | — | 7 / 419 |
| | `ActiveEdges` | — | 7.5877 | — | **0 / 459** |
| | `ActiveEdges + Void` | — | 7.5877 | — | **0 / 456** |
| **C.** 90° **convex** drop-off ledge (`vx=4`, 1 s) | All 3 modes | — | 3.9998 | — | Identical (`endX=6.000, endY=-0.743`) |
| **D. Stress:** Heavy fast sphere (`r=0.25`, `vx=18`, `g=-40`, 1 substep) | Raw | **2.9852** (launch!) | 16.0094 | **-1.9906 (-11.1%)** | 7 / 35 |
| | `ActiveEdges` alone | **0.6667** (=`|g|dt`) | 18.0164 | +0.0164 | **0 / 76** |
| | `ActiveEdges + Void` | **0.6667** (=`|g|dt`) | **18.0001** | **+0.0001** | **0 / 65** |

### Key Discovery (Test D)
`ActiveEdges::FixNormal` alone eliminates 100% of backward snags and vertical launches (`2.985 m/s → 0.667 m/s = |g|·dt`), **but leaves a small forward trailing-edge kick (`+0.0164 m/s`)**: when exiting a triangle across a trailing inactive edge, the edge normal tilts slightly *forward* (aligned with `movementDir`), so the movement-direction guard keeps it. Layering **Terdiman/Jolt face-priority feature voiding** on top voids that trailing edge via the adjacent triangle's face contact, cutting `Δvx` by **164×** (to `+0.0001 m/s`, **19,900× cleaner than raw**) and culling redundant seam contacts (`76 → 65`), while preserving 90° convex ledges identically (Test C).

---

## 6. Architectural Decisions & Next Research Step (Cycle 33)

- **Static mesh midphase:** Use `StaticBvh[T]` (binned-SAH flat BVH, `B=12`, `maxLeafTris=4`, 0-alloc stack traversal) + Woop–Benthin–Wald (2013) watertight ray–triangle + 3-bit `ActiveEdges` + optional Terdiman face-priority voiding (on by default for dynamic bodies).
- **Next wake (Cycle 33, Slot 1):**
  1. Research & benchmark **`HeightField[T]` `O(1)` grid-cell midphase + 2D DDA raycast** (exact active edges computed analytically on the fly without storing a BVH).
  2. Research & benchmark **`ConvexShape[T]` vs `Triangle` narrowphase** (analytic Sphere–Tri, Capsule–Tri, SAT/GJK+EPA Box/Hull–Tri) + multi-triangle manifold clustering/reduction (4-point manifold cap so a box resting across 8 floor triangles produces 1 clean 4-point manifold instead of 32 duplicate contacts).
  3. Audit and diagnose **`rigid_ragdolls_8x6` residual `0.60 allocs/step`** so we can fold the fix into Build Slice 9.

---

## 7. References
- Wald, I. (2007). *On fast Construction of SAH-based Bounding Volume Hierarchies.* IEEE Symposium on Interactive Ray Tracing.
- Woop, S., Benthin, C., & Wald, I. (2013). *Watertight Ray/Triangle Intersection.* Journal of Computer Graphics Techniques (JCGT), 2(1), 65–82.
- Ize, T. (2013). *Robust BVH Ray Traversal.* Journal of Computer Graphics Techniques (JCGT), 2(2), 12–27.
- Ericson, C. (2004). *Real-Time Collision Detection.* Morgan Kaufmann (§5.1.5 Closest Point on Triangle).
- Rouwe, J. (2021–2024). *Jolt Physics* (`Jolt/Physics/Collision/ActiveEdges.h`, `InternalEdgeRemovingCollector.h`, `MeshShape.h`).
- Terdiman, P. (2013). *Contact Generation for Meshes.* CoderCorner (`MeshContacts.pdf`).
