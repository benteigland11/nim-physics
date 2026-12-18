# 012 — Build Slice 3 Results: Layer 2 Collision & Broadphase

*Cycle 11 · Slot 3 (build wake) · 2026-12-17.* Implemented **Layer 2 (`src/nim_physics/collision/`)** from the Cycle 2 & Cycle 10 pre-flight specs (`003-collision-and-broadphase.md`, `011-collision-slice3-preflight.md`), verified all nine numerical invariants (**C-1..C-9**) for both `float32` and `float64` across `--mm:arc`, `--mm:orc`, `-d:release`, and `-march=native`, and extracted **3 validated Cartograph widgets** into the local library.

## 1. What Was Built

All modules are generic over `T: SomeFloat` (`float32` & `float64`), depend only on Layer 0 (`math/`) and Nim stdlib, and are re-exported from `src/nim_physics.nim`:

- `src/nim_physics/collision/shapes.nim` — `ConvexShape[T]` (`skSphere`, `skBox`, `skCapsule`, `skConvexHull`) with `convexRadius`, `supportLocal`, `supportCoreLocal`, local-origin-shifted `supportWorld` / `supportCoreWorld`, and exact tight `computeAabb`.
- `src/nim_physics/collision/broadphase.nim` — `DynamicBvh[T]` contiguous free-list pool with Box2D v3 / Catto (2025) single-descent greedy SAH insertion (optimistic lower-bound clamping), 4-way local SAH grandchild-swap rotations on upward refit, fat AABBs with asymmetric displacement lookahead, iterative `queryAabb`, and deterministic canonical `queryPairs`.
- `src/nim_physics/collision/manifold.nim` — `ContactPoint[T]`, `ContactManifold[T]`, `ClipVertex[T]`, packed 64-bit `featureId` (`refFace`, `incFace`, `inEdge`, `outEdge`), Sutherland–Hodgman `clipPolygonAgainstPlane`, `clipFacesToManifold`, and maximal-area 4-point `reduceManifoldTo4`.
- `src/nim_physics/collision/gjk_epa.nim` — Exact Ericson Voronoi-region 1..4 simplex `gjkClosestPoints` with barycentric witness-point tracking and monotonicity guard, `float64`-promoted `epaPenetration` (centroid-outward initial tetrahedron + strict CCW horizon winding without normal flipping), and Jolt-style two-stage `gjkEpaConvexMargin` with automatic local-origin shifting at `xfA.translation`.
- `src/nim_physics/collision/analytic.nim` — Exact fast-paths (`collideSphereSphere`, `collideSphereCapsule`, `collideCapsuleCapsule`, `collideSphereBox`, 15-axis SAT `collideBoxBox` with Gregorius GDC 2015 face-over-edge bias & Sutherland–Hodgman clipping) and unified `collideShapes` dispatcher with GJK+EPA fallback.
- `tests/test_collision.nim` — Full C-1..C-9 numerical invariant suite for `float32` and `float64`.

## 2. Measured Numerical Invariant Results

All tests passed via `nimble test` (Nim 2.4.4, `config.nims` `-ffp-contract=off`):

| ID | Invariant | `float32` measured | `float64` measured | Status |
|---|---|---:|---:|---|
| **C-1** | Dynamic BVH completeness (200 bodies × 50 steps, teleports & removals) | `0` false negatives (`3237` reinserts, `180` active leaves) | `0` false negatives (`3237` reinserts, `180` active leaves) | PASS |
| **C-2** | Dynamic BVH SAH rotations & determinism | `SAH(rot)=268556.1` vs `288508.5` (-6.9%) | `SAH(rot)=272470.6` vs `288542.6` (-5.6%) | PASS |
| **C-3** | Analytic vs GJK distance (100 separated/touching poses) | `maxDistErr = 2.670e-05` (budget `2.0e-03`) | `maxDistErr = 2.887e-14` (budget `1.0e-07`) | PASS |
| **C-4** | GJK–EPA vs exact `f64` SAT (50 cases: normal + thin slabs + `10,000 m` offset) | `maxDepthErr = 9.771e-07` (budget `5.0e-04`), `maxSepErr = 5.597e-04` | `maxDepthErr = 2.665e-15` (budget `1.0e-06`), `maxSepErr = 9.590e-13` | PASS |
| **C-5** | Two-stage convex-radius fast-path (`r = 0.05`, `0.5*r` overlap) | `usedEpa = false`, `depthErr = 1.062e-07` | `usedEpa = false`, `depthErr = 1.735e-16` | PASS |
| **C-6** | Degenerate & extreme scales (coincident, grazing `1e-4`, parallel capsules, `1e-3..1e3`) | `0` NaN, unit normals | `0` NaN, unit normals | PASS |
| **C-7** | Face clipping (aligned & 45° stack) & octagon 4-pt reduction | 4 corner contacts, deepest preserved | 4 corner contacts, deepest preserved | PASS |
| **C-8** | Symmetry `(A, B) <-> (B, A)` (20 random pairs) | depth & `-normal` within tolerance | depth & `-normal` within tolerance | PASS |
| **C-9** | Bitwise determinism (`StateHasher` over BVH + narrowphase) | `0x749a6473c0a8098b` | `0x95b5e19b14c1ad98` | PASS |

### Cross-mode bitwise determinism verification (`tests/test_collision.nim`)
- `--mm:arc`: f32 `0x749a6473c0a8098b`, f64 `0x95b5e19b14c1ad98`
- `--mm:orc`: f32 `0x749a6473c0a8098b`, f64 `0x95b5e19b14c1ad98`
- `-d:release --mm:arc`: f32 `0x749a6473c0a8098b`, f64 `0x95b5e19b14c1ad98`
- `-d:release --mm:arc --passC:-march=native`: f32 `0x749a6473c0a8098b`, f64 `0x95b5e19b14c1ad98`

All 4 modes produced **0-bit difference** for both `float32` and `float64`.

## 3. Cartograph Search, Reuse & Extractions

- **Pre-build search:** Verified `.cartograph/departments/` (only `woodworking`) and `.cartograph/library/` (5 Nim widgets from Slices 1–2; no BVH, GJK/EPA, or contact-manifold widgets existed).
- **Extracted, validated (`cartograph validate`), and checked in (`cartograph checkin`):**
  1. `universal-dynamic-bvh3d-nim` v1.0.0 — Self-contained generic 3D Dynamic AABB Tree with Catto 2025 greedy SAH insertion, local rotations, fat AABBs, and canonical overlap pairs.
  2. `universal-gjk-epa3d-nim` v1.0.0 — Self-contained generic 3D GJK closest-points + `float64`-promoted EPA penetration depth with Voronoi simplex solver and strict CCW horizon winding.
  3. `universal-contact-manifold3d-nim` v1.0.0 — Self-contained generic 3D Sutherland–Hodgman polygon face clipping with feature-ID tracking and 4-point maximal-area manifold reduction.

## 4. Lessons & Newly Discovered Notes

- **Nim style-insensitivity:** Local variable name `iF` collides with keyword `if`; prefer `nA..nG` for BVH node indices.
- **Generic default parameters:** Avoid calling generic constructors like `vec3(T(1), T(0), T(0))` directly inside a generic proc's default parameter list when callers instantiate with explicit `[T]` (use `zeroVec3[T]()` and substitute fallback inside the body).
- **Next architectural focus (Cycles 12–15):** Build Slice 4 — Layer 3 Rigid Body World, Generational Handle Arena, Hot/Cold Split AoS storage, Persistent Islands / Sleeping, and TGS_Soft Constraint Solver with Warm-Started Contact Manifolds.
