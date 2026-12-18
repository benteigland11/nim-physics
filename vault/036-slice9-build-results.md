# Note 036 — Build Slice 9 Results: Static TriMesh BVH, HeightField, Convex–Triangle Narrowphase & Multi-Manifold World Integration

**Cycle:** 35 (Slot 3 — Build Slice 9)  
**Date:** 2026-12-18  
**Spec:** `035-slice9-preflight.md` (informed by Notes 033 & 034)

---

## 1. What Was Built

| File | Action | Summary |
|---|---|---|
| `src/nim_physics/collision/static_bvh.nim` | **New** | Generic `T: SomeFloat` flat binned-SAH `StaticTriMesh[T]` / `StaticBvhNode[T]` (`32 B` f32 / `56 B` f64 via `bmin, bmax, leftOrFirst, count` packing), Woop–Benthin–Wald (2013) watertight ray–triangle (with f32->f64 edge fallback), Jolt `ActiveEdges` precomputation, `fixupInternalEdgeNormal`, and 0-alloc stack `queryAabbInto` / `raycastTriMesh`. |
| `src/nim_physics/collision/heightfield.nim` | **New** | Generic `T: SomeFloat` `HeightField[T]` with `O(1)` `queryAabbCells`, Amanatides–Woo (1987) 2D DDA + Woop (2013) watertight `raycastHeightField`, `O(1)` analytical `activeEdgeMaskAt` (0 B/tri storage), and `toStaticTriMesh`. |
| `src/nim_physics/collision/tri_narrowphase.nim` | **New** | Zero-alloc Convex–Triangle narrowphase reusing `cg/universal_contact_manifold3d_nim` v1.1.0 (`clipPolygonAgainstPlaneInto`, `clusterContactsByNormalInto`): Sphere (Voronoi + Terdiman face-priority suppression + zero-lever-arm internal-edge projection), Capsule (analytic 2-pt flat segment clip + deterministic endpoint ordering), Box (13-axis SAT + Sutherland–Hodgman clipping), ConvexHull (zero-closure local-origin GJK + float64 stack EPA with exact face-depth fixup on voided internal edges), and 15° normal-cone clustering (`MaxTerrainManifolds = 4`). |
| `src/nim_physics/dynamics/arena.nim` | **Updated** | Added `ColliderKind` (`ckConvex`, `ckTriMesh`, `ckHeightField`) and `staticColliderIdx: int32` to `BodySim[T]` (keeps `ConvexShape[T]` strictly convex with zero `seq` bloat). |
| `src/nim_physics/dynamics/contact_cache.nim` | **Updated** | Upgraded `makePairKey(a, b, clusterId = 0'u8)` to 28-28-8 bit packing preserving strict ascending lexicographic order for multi-manifold terrain warm-starting. |
| `src/nim_physics/dynamics/world.nim` | **Updated** | Added `staticMeshes`, `heightFields`, `computeBodyAabb`, `createStaticTriMeshBody`, `createHeightFieldBody`, `reserveScratch`, multi-manifold `evalNarrowPairMulti` (serial + stride-4 parallel `narrowCounts` + 1-to-1 `colorEdges` + canonical `ia < ib` normal/point flip), terrain `raycast` / `sweepShape` dispatch (fixing two latent bugs in existing `world.raycast`: `queries.raycast` name and `raycastShape` argument order), and `destroyBody` swap-remove AABB fix. |
| `src/nim_physics.nim` | **Updated** | Exported `static_bvh`, `heightfield`, and `tri_narrowphase`. |
| `benchmarks/bench_suite.nim` | **Updated** | Added `reserveScratch` in `buildMultiIslandRagdolls` (fixing `0.60 -> 0.00 allocs/step`), `cloth_swept_ccd_par_24x24` (`T = 1, 2, 4, 8` with hash check & alloc audit), and `terrain_heightfield_16b`. |
| `tests/test_slice9_terrain_and_narrowphase.nim` | **New** | Full `S9-1..S9-8` numerical invariant & determinism verification suite across `float32` and `float64`. |

### Codebase Integration Traps Resolved (Including Newly Caught Ones)
- All 6 traps from `035-slice9-preflight.md` resolved as specified.
- **Extra Trap A (Latent `world.raycast` bugs):** `world.nim` previously called `w.bvh.raycastAabb` (actually `queries.raycast`) and `raycastShape(sim.shape, xf, origin, dir, curMax)` (actual signature `(origin, dir, shape, xf, maxFraction)`). Caught and fixed during S9-6.
- **Extra Trap B (StaticBvhNode f64 alignment padding):** Ordering fields as `bmin, bmax, leftOrFirst, count` yields exact `32 B` (`float32`) and `56 B` (`float64`) with zero padding.
- **Extra Trap C (Voided internal-edge lever arm & seam warm-start persistence):** When `fixupInternalEdgeNormal` voids a sphere's off-axis internal-edge contact to `triNormal`, projecting `localTerrain` directly beneath the sphere along `fixedNormal` eliminates a spurious torque lever arm; combining Terdiman face-priority suppression with stable per-cluster slot `featureId`s eliminates seam-crossing warm-start drops (`max |vy| < 1e-4 m/s` across sphere, box, and capsule).

---

## 2. Measured Verification & Benchmark Results

### Test Suites
- **`nimble test` (Debug, default ARC):** **10 / 10 test files, 200 / 200 `[OK]`**, 0 failures.
- **`tests/test_slice9_terrain_and_narrowphase.nim`:**
  - Debug ARC: **14 / 14 `[OK]`** (`float32` & `float64`: `S9-1..S9-6, S9-8`).
  - Release ARC (`-d:release --mm:arc`): **14 / 14 `[OK]`**.
  - Release ORC (`-d:release --mm:orc`): **14 / 14 `[OK]`**.

### Key Numerical Invariants Verified (`float32` & `float64`)
- **S9-1:** `sizeof(StaticBvhNode[float32]) == 32`, `sizeof(StaticBvhNode[float64]) == 56`; 500/500 exact AABB triangle-set matches vs brute force on `32×32` undulating terrain (`2,048` tris).
- **S9-2:** `0 / 100,000` seam leaks on shared diagonal edge (Woop 2013) in both f32 and f64; `0 / 500` BVH raycast mismatches vs brute force.
- **S9-3:** Sliding sphere, box, and capsule at `v = 5 m/s` across a `16×4` tessellated floor: `max |vy| < 1e-4 m/s` and `|Δvx| < 1e-3 m/s`; 90° convex step produces opposing horizontal impulse.
- **S9-4:** `HeightField` vs `StaticTriMesh`: `0 / 2,048` `activeEdgeMaskAt` mismatches, `0 / 500` AABB mismatches, `0 / 500` Amanatides–Woo DDA raycast mismatches, `0` internal grid seam misses.
- **S9-5:** Flat capsule -> `2` contacts; flat box SAT+Clip -> `4` contacts on `1` manifold; octahedron `skConvexHull` GJK+EPA -> valid depth & normal; 90° V-trough -> `2` orthogonal manifolds (`|dot(n0, n1)| < 1e-4`).
- **S9-6:** Box stack, rolling sphere, and V-trough settle cleanly on both `StaticTriMesh` and `HeightField`; `raycast` and `sweepShape` hit terrain after `destroyBody` swap-remove; **100% bitwise FNV-1a equality** between `step` and `stepParallel(T = 1, 2, 4, 8)` in both f32 and f64.

### Steady-State Allocation Audit & Benchmarks (`nimble bench_allocs`, `-d:release -d:nimAllocStats --mm:arc`)
All **66 / 66** benchmark rows across `f32` and `f64` reported **`0.00 allocs/step`** with **100% bitwise FNV-1a hash equality** across thread counts:

| Scene | Precision | Med (ms) | Steps/s | Allocs/step | Hash |
| --- | :---: | ---: | ---: | ---: | --- |
| `rigid_ragdolls_8x6 (T=1)` | f32 / f64 | 0.1927 / 0.1482 | 5,189.7 / 6,748.5 | **0.00 / 0.00** | `D09819F2BC429B8F` / `B61C245D7A122F75` |
| `rigid_ragdolls_8x6 (T=8)` | f32 / f64 | 0.0725 / 0.0677 | 13,802.1 / 14,767.7 | **0.00 / 0.00** | `D09819F2BC429B8F` / `B61C245D7A122F75` |
| `terrain_heightfield_16b (T=1)` | f32 / f64 | 0.2750 / 0.2564 | 3,636.5 / 3,900.6 | **0.00 / 0.00** | `F325171D835BF1E4` / `7735D1A0AA709AED` |
| `cloth_swept_ccd_par_24x24 (T=1)` | f32 / f64 | 18.6918 / 18.7699 | 53.5 / 53.3 | **0.00 / 0.00** | `D2A44B322076B3A2` / `F26AE0A5F2C202A9` |
| `cloth_swept_ccd_par_24x24 (T=4)` | f32 / f64 | 18.8418 / 18.1994 | 53.1 / 54.9 | **0.00 / 0.00** | `D2A44B322076B3A2` / `F26AE0A5F2C202A9` |
| `cloth_swept_ccd_par_24x24 (T=8)` | f32 / f64 | 36.1440 / 32.7069 | 27.7 / 30.6 | **0.00 / 0.00** | `D2A44B322076B3A2` / `F26AE0A5F2C202A9` |

---

## 3. Cartograph Registry Activity

- **Searched:** `.cartograph/departments/` (only `woodworking`) and `.cartograph/library/universal/` (21 existing widgets; confirmed no static-BVH or heightfield widget existed).
- **Reused & Upgraded:**
  - `universal-contact-manifold3d-nim` **v1.0.0 -> v1.1.0** — added zero-alloc `clipPolygonAgainstPlaneInto`, `reduceManifoldTo4Into`, and `clusterContactsByNormalInto` (imported directly from `cg/` in `tri_narrowphase.nim`). `cartograph validate` PASS, `cartograph checkin` PASS.
  - `universal-gjk-epa3d-nim` v1.1.0 & `universal-aabb3d-nim` v1.0.0 — already installed in `cg/` and aligned.
- **Extracted, Validated & Checked In:**
  - `universal-static-bvh3d-nim` **v1.0.0** — flat binned-SAH `StaticTriMesh[T]` / `StaticBvhNode[T]`, Woop (2013) watertight ray–triangle, and Jolt `ActiveEdges` (`cartograph validate` PASS, `cartograph checkin` PASS).
  - `universal-heightfield3d-nim` **v1.0.0** — generic `HeightField[T]`, `O(1)` cell query, Amanatides–Woo 2D DDA + Woop raycast, and `O(1)` analytical active edges (`cartograph validate` PASS, `cartograph checkin` PASS).

---

## 4. Newly Discovered Open Questions (For Slice 10 / Cycles 36–38)

1. **`cloth_swept_ccd_par_24x24` Parallel Scaling Bottleneck:** Although `cloth_swept_ccd_par_24x24` is 100% bitwise deterministic and `0.00 allocs/step` across `T = 1, 2, 4, 8`, median frame time at `T = 4` (~18.2–18.8 ms) is flat vs `T = 1` (~18.7 ms) and slows at `T = 8` (~32.7–36.1 ms). Profiling per-stage cost (BVH refit, swept pair gen, ACCD narrowphase chunking, and XPBD cloth color buckets) will identify how to unlock multi-core cloth CCD scaling.
2. **Extended Joint Suite / Articulated Multibody:** Prismatic (slider), fixed/weld, cone-twist/swing-twist ragdoll limits, breakable joints, or Featherstone reduced-coordinate articulated chains in `TGS_Soft`.
3. **Soft-Body vs Terrain (`StaticTriMesh` / `HeightField`) Coupling:** Extending `xpbd.nim` so cloth and tetrahedral soft bodies collide against `StaticTriMesh[T]` and `HeightField[T]` in addition to `SoftPlane[T]`.
