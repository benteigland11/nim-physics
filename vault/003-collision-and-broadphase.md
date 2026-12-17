# 003 — Collision Detection & Broadphase Architecture

*Cycle 2 · Slot 2 (research) · 2026-12-17.* Answers OPEN_QUESTIONS "Cycle 2" items 1–4 and specifies the broadphase, narrowphase (analytic + GJK/EPA), and contact manifold architecture plus numerical invariant test plan for **Build Slice 3** (following Slice 1 math and Slice 2 integrators).

## 1. Scope and question

Which broadphase data structure, narrowphase pipeline (analytic vs GJK/EPA), and contact manifold generator should `nim-physics` implement so that both `float32` game scenes and `float64` scientific/engineering simulations are fast, deterministic, and numerically robust?

## 2. Broadphase comparison & decision

| Criterion | Dynamic AABB Tree (Catto GDC 2019; Bullet `btDbvt`) | Sweep-and-Prune (Bullet `btAxisSweep3`) | 4-Wide SIMD QuadTree (Jolt `BroadPhaseQuadTree`) |
|---|---|---|---|
| Coherent motion update | O(log N) only when body leaves fat AABB; O(1) otherwise | O(N + swaps) via insertion sort on sorted axis endpoints | O(log₄ N) + lock-minimizing double-buffered rebuilds |
| Clustered / teleporting bodies | Handles smoothly (re-insert into SAH-optimal sibling) | Degrades toward O(N²) on axis-aligned stacks or large teleports | Handles smoothly; tuned for multithreaded >10k-body worlds |
| Raycast & spatial queries | Native O(log N) traversal with SAH pruning | Poor (must scan axis interval; usually needs secondary BVH) | Native O(log₄ N) SIMD 4-box test |
| Determinism | Deterministic if insertion/removal order & tie-breaks are fixed | Deterministic if sort tie-breaks use body ID | Deterministic given identical API call order |
| Implementation & generic `T` fit | Clean pure-Nim array pool, generic `T: SomeFloat` | Simple, but axis-projection precision/quantization quirks | High complexity (SIMD intrinsics, lock-free node allocators) |

**Decision:** Implement a **Dynamic AABB Tree (binary BVH)** following Catto (GDC 2019) as the primary broadphase.
- **Fat AABBs:** Inflate leaf AABBs by a margin `fatMargin` (configurable, default e.g. `0.1`) plus a velocity/displacement lookahead factor (`2 * displacement`) so coherently moving bodies stay inside their fat box for multiple frames without tree edits.
- **SAH insertion:** Use Surface Area Heuristic branch-and-bound (`cost(S) = area(L ∪ S) + Σ Δarea(ancestors)`, priority queue pruning subtrees whose lower bound `area(L) + inheritedCost` exceeds best cost) to select the best sibling `S` for a new leaf `L`.
- **Tree quality maintenance:** Perform local SAH-improving tree rotations (or AVL height balancing with SAH tie-break) on refit upward from modified leaves.
- **Memory & determinism:** Store nodes in a contiguous `seq[BvhNode[T]]` free-list pool (no heap pointer chasing, ARC/ORC friendly). Canonicalize pair output as `(min(idA, idB), max(idA, idB))` sorted by `(idA, idB)` so downstream narrowphase and solver order is strictly deterministic.
- **Future path:** Keep a `BroadPhase[T]` interface so a Jolt-style 4-wide SIMD quadtree can be added later if multithreaded >10k-body scenes bottleneck broadphase.

## 3. Narrowphase: Analytic Fast-Paths + GJK + EPA

### 3.1 Analytic fast-paths first
For common primitive pairs, dispatch directly to exact analytic routines before falling back to GJK/EPA:
- **Sphere–Sphere**, **Sphere–Capsule**, **Capsule–Capsule** (closest points on segments, exact normal and depth).
- **Sphere–OBB** (clamp sphere center in box local frame; exact outside and inside cases).
- **OBB–OBB** (15-axis SAT: 3 face normals of A, 3 of B, 9 edge-cross axes + face clipping).

This avoids GJK/EPA iteration overhead and eliminates polytope precision artifacts on the highest-frequency shapes.

### 3.2 GJK (Gilbert–Johnson–Keerthi) for general convex shapes
Based on van den Bergen (1999, 2003) and Jolt `GJKClosestPoint.h`:
- Operates on Minkowski difference `A ⊖ B` via support mapping `support(dir) = supportA(dir) - supportB(-dir)`.
- **Convex-radius (margin) two-stage strategy** (Jolt `EPAPenetrationDepth::GetPenetrationDepthStepGJK`):
  1. Run GJK distance query on core shapes (excluding convex radii `rA, rB`) with `maxDistSq = (rA + rB)²`.
  2. If `distSq > (rA + rB)²`: **NotColliding**.
  3. If `0 < distSq <= (rA + rB)²`: **Colliding within convex margin** — compute contact points and normal directly from the GJK closest points adjusted by `rA, rB` without invoking EPA.
  4. Only if `distSq == 0` (core shapes deeply overlap): invoke EPA.
- **Termination & f32 vs f64 robustness:**
  - Separating axis early exit: `dot(v, w) < 0` (or `dot < 0 and dot² > vLenSq * maxDistSq` for distance queries).
  - Relative termination (van den Bergen): stop when `vLenSq - dot(v, w) <= relTol² * vLenSq` or `vLenSq <= absTol²`.
  - Scale tolerances to `T: SomeFloat`: e.g. `relTol = sqrt(epsilon(T)) * 10` (~3.5e-3 for f32, ~1.5e-7 for f64; configurable) and `absTol = sqrt(epsilon(T))`.
  - **Strict monotonicity guard:** track `prevVLenSq`; if the new closest point fails to strictly decrease `vLenSq` (common in f32 near degenerate simplices), terminate and return the previous valid closest point rather than cycling.
  - Hard iteration cap (default 64). Never pass a zero initial search vector `v` (default to `centerB - centerA`, falling back to `(1, 0, 0)`).

### 3.3 EPA (Expanding Polytope Algorithm) for deep penetration
Based on van den Bergen (2001, 2003) and Jolt `EPAPenetrationDepth.h`:
- **Simplex inflation:** If GJK terminates with 1, 2, or 3 points containing the origin, expand to a non-degenerate tetrahedron containing the origin using orthogonal support directions (6 cardinal axes / cross-product normals).
- **Convex-hull horizon expansion (Jolt approach):** Rather than van den Bergen's original edge-splitting (which creates sliver/oblong triangles), maintain an oriented convex hull: pop the closest face to the origin, query support `w` along its outward normal, remove all faces visible from `w` (`dot(n, w - v0) > 0`), and stitch the open horizon boundary edges to `w`.
- **Termination & failure modes:**
  - Converged when `dot(w, faceNormal) - faceDist <= epaTol` (scaled to `T`).
  - Known failure modes: (a) max vertices/faces reached (cap e.g. 64–128 vertices), (b) non-convex or disconnected horizon due to f32 rounding on nearly coplanar faces, (c) degenerate zero-area face normal, (d) origin outside inflated tetrahedron.
  - **Contract:** EPA returns a tagged `EpaStatus` (`esConverged`, `esMaxIterations`, `esDegenerate`) together with the best valid face normal and depth found so far — never `NaN`, never an infinite loop.

## 4. Contact Manifold Generation & Persistent Caching

Following Gregorius (GDC 2015, *Robust Contact Creation for Physics Simulations*) and Jolt `ManifoldBetweenTwoFaces.h`:
1. **Axis selection bias (SAT):** Apply a small relative + absolute bias preferring face axes over edge–edge axes (e.g. `sepEdge > sepFace * 0.95 + tol`) and preferring the cached previous-frame axis to prevent frame-to-frame normal flipping on resting stacks.
2. **Face clipping (Sutherland–Hodgman):**
   - Choose the **reference face** (face whose normal is most aligned with the separating/contact normal) and the **incident face** (most anti-aligned face on the other shape).
   - Clip the incident polygon against the **side planes** of the reference face (do *not* clip against the reference face plane itself — extra intersection vertices add no solver stability).
   - Discard vertices whose signed distance above the reference face exceeds `maxContactDistance` (0 for strict penetration, small positive speculative margin if enabled).
   - Project surviving points onto the reference face plane for manifold coherence.
   - **Hull authoring rule:** Merge coplanar/nearly-coplanar faces (e.g. dihedral angle < 10°) on convex hulls so clipping sees the full face.
3. **Edge–edge contacts:** Compute closest points `(pA, pB)` between the two witness edges, place contact at midpoint `(pA + pB) / 2`, and orient normal `normalize(eA × eB)` from A to B.
4. **Manifold reduction to ≤4 points** (Jolt `PruneContactPoints` / Gregorius):
   - When >4 clipped points remain, select:
     1. `p0`: deepest penetration point.
     2. `p1`: point farthest from `p0`.
     3. `p2`: point maximizing signed triangle area `|(p1 - p0) × (p - p0)|`.
     4. `p3`: point maximizing quad area (farthest point on the opposite side of triangle edges).
   - Always preserves deepest contact and maximal support polygon area for stable stacking.
5. **Persistent contact caching (warm starting):**
   - Each contact point stores `localA`, `localB`, `normal`, `penetration`, `featureId: uint64` (encoding reference/incident face/edge indices), and cached impulses `(normalImpulse, tangentImpulse1, tangentImpulse2)`.
   - Across steps, match new contacts to cached contacts by `featureId` (or within `matchRadius` in local space) to transfer warm-start impulses; drop cached contacts if world separation or tangential drift exceeds threshold.

## 5. Proposed Build Slice 3 API (`src/nim_physics/collision/`)

```nim
# broadphase.nim
type
  ProxyId* = distinct int32
  BodyPair* = object
    a*, b*: int32   # invariant: a < b
  DynamicBvh*[T: SomeFloat] = object
    ...

proc insert*[T](tree: var DynamicBvh[T]; userId: int32; bounds: Aabb[T]; fatMargin: T): ProxyId
proc remove*[T](tree: var DynamicBvh[T]; proxy: ProxyId)
proc update*[T](tree: var DynamicBvh[T]; proxy: ProxyId; bounds: Aabb[T]; displacement: Vec3[T]): bool
proc queryAabb*[T](tree: var DynamicBvh[T]; bounds: Aabb[T]; outIds: var seq[int32])
proc queryPairs*[T](tree: var DynamicBvh[T]; outPairs: var seq[BodyPair])   # canonical, sorted

# gjk.nim & epa.nim
type
  SupportFn*[T] = proc (dir: Vec3[T]): Vec3[T] {.closure.}
  GjkResult*[T: SomeFloat] = object
    intersecting*: bool
    distance*: T
    pointA*, pointB*, normal*: Vec3[T]
    simplex*: array[4, Vec3[T]]
    simplexCount*: int
    iterations*: int

  EpaStatus* = enum esConverged, esMaxIterations, esDegenerate
  EpaResult*[T: SomeFloat] = object
    status*: EpaStatus
    normal*: Vec3[T]
    depth*: T
    pointA*, pointB*: Vec3[T]
    iterations*: int

proc gjkClosestPoints*[T](suppA, suppB: SupportFn[T]; initDir: Vec3[T]; relTol, absTol: T; maxIter = 64): GjkResult[T]
proc epaPenetration*[T](suppA, suppB: SupportFn[T]; gjk: GjkResult[T]; tol: T; maxIter = 64): EpaResult[T]

# manifold.nim
type
  ContactPoint*[T: SomeFloat] = object
    worldA*, worldB*, localA*, localB*: Vec3[T]
    penetration*: T
    featureId*: uint64
    normalImpulse*, tangentImpulse1*, tangentImpulse2*: T
  ContactManifold*[T: SomeFloat] = object
    normal*: Vec3[T]          # unit vector from A to B
    points*: array[4, ContactPoint[T]]
    count*: int

proc clipFacesToManifold*[T](refVerts, incVerts: openArray[Vec3[T]]; refNormal: Vec3[T]; maxDist: T): ContactManifold[T]
proc reduceManifoldTo4*[T](pts: openArray[Vec3[T]]; depths: openArray[T]; normal: Vec3[T]): seq[int]
```

## 6. Numerical Invariant Test Plan (Build Slice 3) — `float32` and `float64`

| ID | Test | Pass criterion |
|---|---|---|
| C-1 | Dynamic BVH completeness vs brute-force O(N²) | For 200 random moving AABBs over 50 steps (including teleports and removals), `queryPairs` returns a **superset** of all brute-force overlapping pairs (zero false negatives) and exact match on tight AABB queries |
| C-2 | Dynamic BVH SAH & determinism | Tree total internal surface area decreases after rotations vs unbalanced insertion; two identical runs produce bit-identical pair lists |
| C-3 | Analytic vs GJK agreement (separated & touching) | Sphere–Sphere, Sphere–OBB, Capsule–Capsule, OBB–OBB across 100 random poses: GJK distance matches analytic within `O(sqrt(eps(T)))`, and witness points satisfy `|pA - pB| ≈ distance` |
| C-4 | GJK–EPA penetration depth vs analytic | Overlapping Sphere–Sphere and OBB–OBB across 50 random poses: EPA depth and normal match analytic within `O(sqrt(eps(T)))`; translating B by `normal * depth` separates shapes to `distance ≈ 0` |
| C-5 | Convex-radius fast-path | Two boxes with convex margin `r` overlapping by `0.5 * r` resolve via GJK margin step without invoking EPA |
| C-6 | Degenerate & edge cases | Coincident centers, grazing/coplanar faces, sliver triangles, extreme scales (`1e-3` and `1e3`): GJK/EPA never return `NaN`, never loop past `maxIter`, and return unit normals |
| C-7 | Face clipping & 4-point reduction | Axis-aligned and rotated box-on-box face contact yields 4 corner contacts with symmetric area; 8-point octagonal overlap reduces to 4 points containing the deepest point and maximal area |
| C-8 | Symmetry invariant | Swapping shapes `(A, B) -> (B, A)` preserves distance/depth and negates contact normal (up to tie-breaking on symmetric axes) |
| C-9 | Determinism | Bitwise identical results across repeated runs in both `float32` and `float64` |

## 7. Cartograph Search & Build Slice 1 Readiness (Approaching Slot 3)

- **Cartograph library search (this wake):** `.cartograph/` is linked to the workstation library and departments. The local library currently contains only 5 `modeling` widgets (SendCutSend DFM, rounded-rect clearance, router jig, cut-list nesting, lumber sizing) and 1 department (`woodworking`). **No collision, BVH, GJK/EPA, or math widgets exist** to reuse.
- **Cartograph Nim widget rules verified** via `cartograph notes --language nim --domain universal`:
  - Pure procedures use `func`; `proc` only when side effects exist.
  - Export public symbols with `*`; camelCase for funcs/vars, PascalCase for types.
  - Use `std/` prefix for stdlib imports (`import std/unittest`, `import std/math`, `import std/fenv`).
  - No `echo`, `quit()`, `{.importc.}`, `{.compile.}`, `{.global.}`, or OS `when defined(...)` in `src/`.
  - No project-specific names or terminology in widget `src/`, `tests/`, `examples/`; widgets must be fully self-contained (no widget-to-widget dependencies).
- **Build Slice 1 (next wake — Cycle 3, Slot 3) readiness:**
  - API spec and invariant tests M-S1..M-A4 are finalized in `001-math-and-nim-precision.md` §9–§11.
  - **Cartograph extraction candidates for Cycle 3:** once `nimble test` passes for Slice 1, extract at least one clean, self-contained, reusable Nim math widget (e.g. `universal-aabb3d-nim` or `universal-quat3d-nim`), run `cartograph validate`, and `cartograph checkin` only on passing validation.
  - **Future extraction candidates for Slice 3:** `gamedev-dynamic-bvh-nim` and `gamedev-gjk-epa-nim`.

## 8. References

- E. Catto, "Dynamic Bounding Volume Hierarchies", GDC 2019 — https://box2d.org/files/ErinCatto_DynamicBVH_GDC2019.pdf
- D. Gregorius, "Robust Contact Creation for Physics Simulations", GDC 2015 — https://steamcdn-a.akamaihd.net/apps/valve/2015/DirkGregorius_Contacts.pdf
- G. van den Bergen, "A Fast and Robust GJK Implementation for Collision Detection of Convex Objects", *Journal of Graphics Tools* 4(2) (1999) 7–25; *Collision Detection in Interactive 3D Environments*, Morgan Kaufmann, 2003.
- G. van den Bergen, "Proximity Queries and Penetration Depth Computation on 3D Game Objects", GDC 2001 — https://graphics.stanford.edu/courses/cs468-01-fall/Papers/van-den-bergen.pdf
- J. Rouwe, Jolt Physics (`BroadPhaseQuadTree.h`, `GJKClosestPoint.h`, `EPAPenetrationDepth.h`, `ManifoldBetweenTwoFaces.h`) — https://github.com/jrouwe/JoltPhysics
