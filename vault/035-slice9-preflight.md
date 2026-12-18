# Note 035 — Build Slice 9 Pre-Flight Spec: Static TriMesh BVH, HeightField, Convex–Triangle Narrowphase & Multi-Manifold World Integration

**Cycle:** 34 (Slot 2 — Pre-Flight)  
**Target Build:** Cycle 35 (Slot 3 — Build Slice 9)  
**Inputs:** Note 033 (Static TriMesh BVH, Woop 2013 watertight ray–triangle, Jolt ActiveEdges + Terdiman face-priority voiding), Note 034 (`HeightField[T]` `O(1)` midphase + Amanatides–Woo 2D DDA, Convex–Triangle narrowphase, 15° normal-clustered 4-point manifold reduction, `rigid_ragdolls_8x6` alloc audit), and live codebase audit of `src/nim_physics/{collision,dynamics}/`, `benchmarks/bench_suite.nim`, and `.cartograph/library/universal/`.

---

## 1. Slice 9 Scope & Module Map

| File | Action | Purpose |
|---|---|---|
| `src/nim_physics/collision/static_bvh.nim` | **New** | Generic `T: SomeFloat` flat binned-SAH `StaticBvh[T]` (`32 B` f32 / `56 B` f64 nodes), `StaticTriMesh[T]`, Woop (2013) watertight ray–triangle, Jolt `ActiveEdges` precomputation & Terdiman face-priority internal-edge normal voiding, 0-alloc stack AABB & raycast queries. |
| `src/nim_physics/collision/heightfield.nim` | **New** | Generic `T: SomeFloat` `HeightField[T]` with `O(1)` cell-range AABB query, Amanatides–Woo (1987) 2D DDA + Woop (2013) watertight raycast, and `O(1)` analytical active-edge bitmask (`0 B/tri` storage). |
| `src/nim_physics/collision/tri_narrowphase.nim` | **New** | Zero-alloc Convex–Triangle narrowphase: Sphere (Voronoi + active-edge void), Capsule (analytic 2-pt flat segment clip + active-edge void), Box (SAT + Sutherland–Hodgman clip via `universal-contact-manifold3d-nim`), ConvexHull (GJK+stack EPA via `universal-gjk-epa3d-nim`), and 15° normal-clustered 4-point manifold reduction (`MaxTerrainManifolds = 4`). |
| `src/nim_physics/collision/manifold.nim` | **Update** | Re-export / align zero-alloc `clipPolygonAgainstPlaneInto`, `reduceManifoldTo4Into`, and `clusterContactsByNormalInto` with `universal-contact-manifold3d-nim` v1.1.0. |
| `src/nim_physics/dynamics/arena.nim` | **Update** | Add lightweight `ColliderKind` (`ckConvex`, `ckTriMesh`, `ckHeightField`) + `staticColliderIdx: int32` to `BodySim[T]` (keeps `ConvexShape[T]` strictly convex, zero `seq` bloat). |
| `src/nim_physics/dynamics/contact_cache.nim` | **Update** | Upgrade `makePairKey(a, b, clusterId = 0'u8)` to 28-28-8 bit packing so multi-manifold terrain pairs warm-start cleanly with strict ascending key order. |
| `src/nim_physics/dynamics/world.nim` | **Update** | Add `staticMeshes`, `heightFields`, `createStaticTriMeshBody`, `createHeightFieldBody`, `computeBodyAabb`, `reserveScratch`, multi-manifold `evalNarrowPairMulti` (serial + parallel), terrain `raycast` / `sweepShape` dispatch, and `destroyBody` AABB fix. |
| `src/nim_physics.nim` | **Update** | Export `static_bvh`, `heightfield`, `tri_narrowphase`. |
| `benchmarks/bench_suite.nim` | **Update** | Add `cloth_swept_ccd_par` (`T = 1, 2, 4, 8` with hash check & alloc audit); pre-reserve scratch in `rigid_ragdolls_8x6` to verify `0.00 allocs/step`. |
| `tests/test_slice9_terrain_and_narrowphase.nim` | **New** | Full `S9-1..S9-8` verification suite across `float32` and `float64`. |

---

## 2. Six Codebase Integration Traps Caught Before Coding

1. **Trap 1 — `BodySim[T]` Bloat & `destroyBody` Swap-Remove AABB (`arena.nim:36`, `world.nim:130-139`):**
   - Embedding `StaticTriMesh[T]` or `HeightField[T]` inside `ConvexShape[T]` would bloat every dynamic `BodySim[T]` with multiple `seq` headers and pollute `supportLocal` / `supportCoreLocal`.
   - **Fix:** Keep `ConvexShape[T]` strictly convex. Store `staticMeshes*: seq[StaticTriMesh[T]]` and `heightFields*: seq[HeightField[T]]` on `PhysicsWorld[T]`, and add `colliderKind*: ColliderKind` (default `ckConvex`) and `staticColliderIdx*: int32` (default `-1'i32`) to `BodySim[T]`.
   - Add `computeBodyAabb(w: PhysicsWorld[T]; denseIdx: int): Aabb[T]` that dispatches on `colliderKind` (`ckConvex` -> `computeAabb(sim.shape, xf)`, `ckTriMesh` -> `transformed(w.staticMeshes[idx].bounds, xf)`, `ckHeightField` -> `transformed(w.heightFields[idx].bounds, xf)`). Call `computeBodyAabb` in `createBody`, `createStaticTriMeshBody`, `createHeightFieldBody`, **and** `destroyBody` when swap-removing `lastIdx` into `dIdx`.
   - `createStaticTriMeshBody` and `createHeightFieldBody` always create `btStatic` bodies (`invMass = 0`, `invInertiaBody = 0`).

2. **Trap 2 — Multi-Manifold `PairKey` Collision & Cluster Stability (`contact_cache.nim:20`):**
   - `makePairKey(a, b)` currently packs `(uint64(lo) shl 32) or uint64(hi)`. A dynamic body resting in a 90° V-trough on a `TriMesh` or `HeightField` emits 2 clustered manifolds for the same `(ia, ib)` pair, which would produce duplicate keys in `ContactCache.prev` and break `lookupPrevIndex` binary search and `transferWarmStart` sorted-merge.
   - **Fix:** Pack `(lo: 28 bits, hi: 28 bits, clusterId: 8 bits)`:
     ```nim
     func makePairKey*(a, b: int32; clusterId: uint8 = 0'u8): PairKey {.inline.} =
       let lo = uint64(uint32(min(a, b)) and 0x0FFF_FFFF'u32)
       let hi = uint64(uint32(max(a, b)) and 0x0FFF_FFFF'u32)
       (lo shl 36) or (hi shl 8) or uint64(clusterId)
     ```
     Supports up to `268,435,455` bodies and `256` clusters/pair, and preserves **strict ascending lexicographic order** as `k` advances over sorted `w.scratch.pairs` and `c` advances over `0 ..< count` — zero extra sorting, zero allocations.
   - **Cluster-order determinism:** Before emitting `clusterId = 0 ..< nClusters`, sort the `<= 4` clusters lexicographically by `(normal.x, normal.y, normal.z)` so multi-wall normals (e.g., left/right trough walls) keep identical `clusterId`s across frames for stable warm-starting.

3. **Trap 3 — Parallel Narrowphase Multi-Manifold Buffers & 1-to-1 `colorEdges` Invariant (`world.nim:985-1002`, `1216-1260`):**
   - `narrowManifolds`, `narrowContacts`, and `narrowValid` currently assume at most 1 manifold per broadphase pair.
   - **Fix:** Replace `narrowValid: seq[bool]` with `narrowCounts: seq[uint8]` and size `narrowManifolds` and `narrowContacts` to `>= nPairs * MaxTerrainManifolds` (stride `MaxTerrainManifolds = 4`, slot `k * 4 + c`).
   - **Critical invariant:** `graph_color.nim` indexes constraints `0 ..< colorEdges.len` directly into `w.scratch.contacts`. When a pair produces `count > 1` manifolds, both serial and parallel merge loops **must** append `count` entries to `w.scratch.colorEdges` (one per `SolverContact`). Because all `count` contacts share the same dynamic body index (with static endpoint `-1'i32`), greedy bitmask coloring automatically assigns them distinct colors, eliminating any parallel write race on the dynamic body.

4. **Trap 4 — Normal Sign Convention on Canonical `ia < ib` Terrain Pairs (`manifold.nim:13`):**
   - `ContactManifold.normal` always points **from body A (`ia`) to body B (`ib`)`. Because broadphase pairs canonicalize `ia < ib`, the static terrain body may be either `ia` or `ib`.
   - **Fix:** Standardize `collideConvexVsTriMesh` and `collideConvexVsHeightField` to return manifolds whose `normal` points **from terrain to convex** (outward terrain normal) with `worldA`/`localA` on terrain and `worldB`/`localB` on convex. In `evalNarrowPairMulti`, if `ia` is convex and `ib` is terrain, flip `m.normal = -m.normal` and swap `worldA <-> worldB` and `localA <-> localB` on every point before building `SolverContact`.

5. **Trap 5 — `universal-contact-manifold3d-nim` v1.0.0 Lacks Zero-Alloc `*Into` Procs:**
   - Direct inspection of `.cartograph/library/universal/universal-contact-manifold3d-nim/src/contact_manifold3d_lib.nim` confirmed v1.0.0 only exports allocating `seq`-returning `clipPolygonAgainstPlane` and `reduceManifoldTo4`, and is not yet installed in `cg/`.
   - **Fix:** In Cycle 35, run `cartograph install universal-contact-manifold3d-nim`, upgrade it to v1.1.0 with zero-alloc `clipPolygonAgainstPlaneInto`, `reduceManifoldTo4Into`, and `clusterContactsByNormalInto`, run `cartograph validate` + `cartograph checkin`, and import it from `cg/` in `tri_narrowphase.nim` (and align `manifold.nim`).

6. **Trap 6 — Eliminating `rigid_ragdolls_8x6` First-Impact Allocations (`0.60 -> 0.00 allocs/step`):**
   - Note 034 showed 12 one-time `WorldScratch` / `ContactCache` growths at frame 24 when ragdolls first strike the ground (`deallocs = 0`).
   - **Fix:** Add `proc reserveScratch*[T: SomeFloat](w: var PhysicsWorld[T]; maxBodies, maxPairs, maxContacts: int)` that pre-reserves `scratch.{pairs, bvhStack, contacts, islandEdges, colorEdges, ufParent, ufRank, rootToIsland, bodyMask, pairRadixBuf, narrowManifolds, narrowContacts, narrowCounts, activeIslands, islandWork}`, `cache.{prev, curr}`, `lastIslands.{islandOf, members}` (inner cap), `lastColors.{colorOf, buckets}` (24 buckets with inner cap), and `scratch.{islandContacts, islandJoints}` (inner cap). Call from `initWorld` with defaults `(initialBodyCap, initialBodyCap * 4, initialBodyCap * 4)`, and ensure `buildMultiIslandRagdolls` reserves for its peak contact count.

---

## 3. Frozen Module APIs (`T: SomeFloat`)

### 3.1 `src/nim_physics/collision/static_bvh.nim` (Extracted as `universal-static-bvh3d-nim`)

```nim
const
  StaticBvhLeafCapacity* = 4
  StaticBvhBins* = 12
  StaticBvhMaxStack* = 64
  ActiveEdge01* = 1'u8  ## bit 0: edge v0 -> v1
  ActiveEdge12* = 2'u8  ## bit 1: edge v1 -> v2
  ActiveEdge20* = 4'u8  ## bit 2: edge v2 -> v0
  ActiveEdgeAll* = 7'u8

type
  StaticBvhNode*[T: SomeFloat] = object
    ## 32 bytes for float32, 56 bytes for float64 (packed flat array).
    bmin*: Vec3[T]
    leftOrFirst*: int32  ## internal: left child idx; leaf: first index in triOrder
    bmax*: Vec3[T]
    count*: int32        ## 0 => internal (right child = leftOrFirst + 1); >0 => leaf tri count

  TriRayHit*[T: SomeFloat] = object
    hit*: bool
    triIdx*: int32
    fraction*: T
    u*, v*: T            ## barycentric coords (w = 1 - u - v)
    point*: Vec3[T]
    normal*: Vec3[T]

  StaticTriMesh*[T: SomeFloat] = object
    verts*: seq[Vec3[T]]
    indices*: seq[array[3, int32]]
    faceNormals*: seq[Vec3[T]]
    activeEdges*: seq[uint8]       ## 3-bit Jolt ActiveEdges mask per triangle
    triOrder*: seq[int32]          ## leaf-reordered triangle indices
    nodes*: seq[StaticBvhNode[T]]
    bounds*: Aabb[T]

proc buildStaticTriMesh*[T: SomeFloat](
  verts: openArray[Vec3[T]];
  indices: openArray[array[3, int32]];
  cosActiveThreshold: T = T(0.9961946980917455); ## cos(5 deg)
): StaticTriMesh[T]

func woopRayTriangle*[T: SomeFloat](
  origin, dir: Vec3[T];
  v0, v1, v2: Vec3[T];
  maxFraction: T;
): tuple[hit: bool, fraction, u, v: T] {.inline, gcsafe.}

func queryAabbInto*[T: SomeFloat](
  mesh: StaticTriMesh[T];
  localQuery: Aabb[T];
  outTris: var openArray[int32];
): int {.gcsafe.}

func raycastTriMesh*[T: SomeFloat](
  mesh: StaticTriMesh[T];
  localOrigin, localDir: Vec3[T];
  maxFraction: T = T(1);
): TriRayHit[T] {.gcsafe.}

func fixupInternalEdgeNormal*[T: SomeFloat](
  triNormal: Vec3[T];
  activeMask: uint8;
  contactNormal: Vec3[T];
  voronoiRegion: int; ## 0=face, 1=edge01, 2=edge12, 3=edge20, 4=v0, 5=v1, 6=v2
): Vec3[T] {.inline, gcsafe.}
```

### 3.2 `src/nim_physics/collision/heightfield.nim` (Extracted as `universal-heightfield3d-nim`)

```nim
type
  HeightField*[T: SomeFloat] = object
    nx*, nz*: int32          ## grid vertex counts (>= 2)
    cellSizeX*, cellSizeZ*: T
    invCellSizeX*, invCellSizeZ*: T
    origin*: Vec3[T]
    heights*: seq[T]         ## row-major: heights[iz * nx + ix]
    minH*, maxH*: T
    bounds*: Aabb[T]

proc initHeightField*[T: SomeFloat](
  nx, nz: int;
  cellSizeX, cellSizeZ: T;
  heights: openArray[T];
  origin: Vec3[T] = zeroVec3[T]();
): HeightField[T]

func cellTriangles*[T: SomeFloat](
  hf: HeightField[T];
  cx, cz: int32;
  upper: bool;
): array[3, Vec3[T]] {.inline, gcsafe.}

func activeEdgeMaskAt*[T: SomeFloat](
  hf: HeightField[T];
  cx, cz: int32;
  upper: bool;
  cosActiveThreshold: T = T(0.9961946980917455);
): uint8 {.inline, gcsafe.}

func queryAabbCells*[T: SomeFloat](
  hf: HeightField[T];
  localQuery: Aabb[T];
): tuple[minCx, maxCx, minCz, maxCz: int32, valid: bool] {.inline, gcsafe.}

func raycastHeightField*[T: SomeFloat](
  hf: HeightField[T];
  localOrigin, localDir: Vec3[T];
  maxFraction: T = T(1);
): TriRayHit[T] {.gcsafe.}
```

### 3.3 `src/nim_physics/collision/tri_narrowphase.nim`

```nim
const
  MaxTerrainManifolds* = 4
  MaxCandidateTris* = 256
  MaxRawTriContacts* = 128

type
  RawTriContact*[T: SomeFloat] = object
    worldTerrain*: Vec3[T]
    worldConvex*: Vec3[T]
    normal*: Vec3[T]     ## unit vector from terrain to convex
    penetration*: T
    featureId*: uint64

func collideConvexVsTriMesh*[T: SomeFloat](
  shape: ConvexShape[T];
  xfConvex: Transform[T];
  mesh: StaticTriMesh[T];
  xfMesh: Transform[T];
  speculativeMargin: T;
  outManifolds: var array[MaxTerrainManifolds, ContactManifold[T]];
): int {.gcsafe.}

func collideConvexVsHeightField*[T: SomeFloat](
  shape: ConvexShape[T];
  xfConvex: Transform[T];
  hf: HeightField[T];
  xfHf: Transform[T];
  speculativeMargin: T;
  outManifolds: var array[MaxTerrainManifolds, ContactManifold[T]];
): int {.gcsafe.}
```

- **Dispatcher per shape kind (all 0 heap allocs):**
  - `skSphere`: Ericson §5.1.5 Voronoi closest point + `fixupInternalEdgeNormal` + Terdiman face-priority suppression.
  - `skCapsule`: Analytic segment-vs-triangle with parallel-segment clipping onto triangle interior (emits 2 contacts for flat resting capsule) + `fixupInternalEdgeNormal`.
  - `skBox`: 13-axis SAT (1 tri face + 3 box faces + 9 edge crosses) + Sutherland–Hodgman polygon clipping via `universal-contact-manifold3d-nim` `clipPolygonAgainstPlaneInto` + `fixupInternalEdgeNormal`.
  - `skConvexHull`: Local-origin GJK + 15.6 KB stack EPA via `universal-gjk-epa3d-nim` v1.1.0 + `fixupInternalEdgeNormal`.
- **Normal-Cone Clustering (`cos(15°) = 0.9659258`):** Groups `rawContacts[0 ..< nRaw]` into at most `MaxTerrainManifolds = 4` normal clusters, reduces each cluster to `<= 4` points via `reduceManifoldTo4Into`, sorts clusters lexicographically by `(normal.x, normal.y, normal.z)` for deterministic `clusterId` warm-starting, and populates `localA`/`localB`.

### 3.4 `PhysicsWorld[T]` Additions (`dynamics/world.nim`)

```nim
proc createStaticTriMeshBody*[T: SomeFloat](
  w: var PhysicsWorld[T];
  mesh: StaticTriMesh[T];
  pos: Vec3[T] = zeroVec3[T]();
  rot: Quat[T] = identityQuat[T]();
  friction: T = T(0.5);
  restitution: T = T(0.0);
  userData: uint64 = 0'u64;
): BodyHandle

proc createHeightFieldBody*[T: SomeFloat](
  w: var PhysicsWorld[T];
  hf: HeightField[T];
  pos: Vec3[T] = zeroVec3[T]();
  rot: Quat[T] = identityQuat[T]();
  friction: T = T(0.5);
  restitution: T = T(0.0);
  userData: uint64 = 0'u64;
): BodyHandle

proc reserveScratch*[T: SomeFloat](
  w: var PhysicsWorld[T];
  maxBodies: int;
  maxPairs: int;
  maxContacts: int;
)
```

- `raycast` and `sweepShape` dispatch on `sim.colliderKind`:
  - `ckTriMesh`: transform ray into mesh local frame -> `raycastTriMesh` -> transform hit point & normal back to world frame. For `sweepShape`, query local swept AABB via `queryAabbInto` and run `castShape` against each triangle (as 3-vertex `skConvexHull` or thin triangle support).
  - `ckHeightField`: transform ray into HF local frame -> `raycastHeightField` -> transform hit back. For `sweepShape`, iterate `queryAabbCells` and cast against each cell's 2 triangles.

---

## 4. Numerical Invariant & Verification Gates (`S9-1..S9-8`)

All gates must pass for **both `float32` and `float64`** under `nimble test` (plus Release ARC/ORC & `nimble bench_allocs`):

| Gate | Invariant / Acceptance Criterion |
|---|---|
| **S9-1** | **`StaticBvh` AABB Parity & Memory:** `100%` exact triangle-set match vs brute-force across 500 random AABB queries on a `32×32` undulating terrain (`2,048` tris); `sizeof(StaticBvhNode[float32]) == 32`, `sizeof(StaticBvhNode[float64]) == 56`; `0` heap allocs during queries. |
| **S9-2** | **Watertight Ray–Triangle & BVH Raycast:** `0 / 100,000` seam leaks on shared/diagonal edges (Woop 2013) in both f32 and f64; `0 / 500` mismatches vs brute-force raycast on `32×32` terrain. |
| **S9-3** | **Active-Edge Ghost-Collision Elimination & Ledge Preservation:** Sliding sphere, box, and capsule at `v = 5 m/s` across a flat multi-triangle tessellated floor exhibit `max |vy| < 1e-4 m/s` (zero ghost bounce) and `|Δvx| < 1e-3 m/s`; hitting a 90° convex step produces a real horizontal opposing impulse (ledge preserved). |
| **S9-4** | **`HeightField[T]` Parity vs `StaticTriMesh[T]`:** Exact `0` mismatches on 500 AABB queries, `0` mismatches on 500 Amanatides–Woo DDA raycasts + `0` seam leaks across internal grid seams, `0` mismatches on analytical `O(1)` `activeEdgeMaskAt` vs mesh `activeEdges`, and `0` heap allocs. |
| **S9-5** | **Convex–Triangle Narrowphase & Clustering:** Flat capsule produces 2 contacts; flat box SAT+Clip produces 4 contacts; `skConvexHull` GJK+EPA produces valid penetration & normal; 32-tri flat floor collapses to `1` manifold (`<= 4` pts) while 90° V-trough preserves `2` manifolds (`|dot(n0, n1)| < 1e-4`), all at `0` heap allocs. |
| **S9-6** | **`PhysicsWorld` Terrain Dynamics, Queries & Bitwise Parallel Determinism:** Box stack, rolling sphere, and V-trough box settle cleanly on both `StaticTriMesh` and `HeightField`; `raycast` and `sweepShape` hit terrain accurately; `destroyBody` swap-remove preserves terrain AABB; **100% bitwise FNV-1a equality** between `step` and `stepParallel(T=1, 2, 4, 8)` in f32 and f64. |
| **S9-7** | **Zero Steady-State Allocations:** `nimble bench_allocs` reports `0.00 allocs/step` for `rigid_ragdolls_8x6` (fixing the previous `0.60 allocs/step`) and for a dynamic-on-terrain world scene. |
| **S9-8** | **`cloth_swept_ccd_par` Benchmark:** New benchmark scene in `benchmarks/bench_suite.nim` runs `stepSoftBodyParallel` across `T = 1, 2, 4, 8` with `100%` bitwise FNV-1a hash equality across all thread counts and `0.00 allocs/step`. |

---

## 5. Cartograph Reuse & Extraction Plan (Verified Against `.cartograph/`)

- **Departments checked:** `.cartograph/departments/` contains only `woodworking`; no physics department exists.
- **Reuse & Upgrade (existing widgets in `.cartograph/library/universal/`):**
  1. `universal-contact-manifold3d-nim` (v1.0.0 -> **v1.1.0**): install into `cg/`, add zero-alloc `clipPolygonAgainstPlaneInto`, `reduceManifoldTo4Into`, and `clusterContactsByNormalInto`, run `cartograph validate` + `cartograph checkin`, and import from `cg/`.
  2. `universal-gjk-epa3d-nim` (v1.1.0, already in `cg/`): reuse stack-buffered `gjkEpaConvexMargin` / `epaPenetration` for `skConvexHull` vs triangle narrowphase.
  3. `universal-aabb3d-nim` (already in `.cartograph/library/universal/`): install or align AABB types/overlaps.
- **Extract (confirmed absent from `.cartograph/library/universal/`):**
  1. `universal-static-bvh3d-nim` — flat binned-SAH `StaticBvh[T]`, Woop (2013) watertight ray–triangle, Jolt `ActiveEdges` precomputation & internal-edge normal voiding, with full f32/f64 unit tests and offline example.
  2. `universal-heightfield3d-nim` — generic `T: SomeFloat` `HeightField[T]`, `O(1)` AABB cell range, Amanatides–Woo (1987) 2D DDA + Woop (2013) raycast, and `O(1)` analytical active edges, with full f32/f64 unit tests and offline example.

---

## 6. Cycle 35 (Build Slice 9) Execution Order

1. Install & upgrade `universal-contact-manifold3d-nim` to v1.1.0 (`*Into` + normal clustering) -> `cartograph validate` + `cartograph checkin`.
2. Implement `src/nim_physics/collision/static_bvh.nim` and `src/nim_physics/collision/heightfield.nim`.
3. Implement `src/nim_physics/collision/tri_narrowphase.nim` (reusing `universal-contact-manifold3d-nim` and `universal-gjk-epa3d-nim`).
4. Update `arena.nim`, `contact_cache.nim`, `world.nim`, and `nim_physics.nim` with all 6 integration trap fixes.
5. Add `tests/test_slice9_terrain_and_narrowphase.nim` (`S9-1..S9-8`) and `cloth_swept_ccd_par` + `reserveScratch` in `benchmarks/bench_suite.nim`.
6. Run `nimble test`, `nimble bench_allocs`, and Release ARC/ORC checks; fix any failure before committing.
7. Extract, validate, and check in `universal-static-bvh3d-nim` and `universal-heightfield3d-nim`.
8. Record results in `vault/036-slice9-build-results.md`, update `INDEX.md`, `ARCHITECTURE.md`, `OPEN_QUESTIONS.md`, and `CYCLE_STATE.json`, and commit locally on `main`.
