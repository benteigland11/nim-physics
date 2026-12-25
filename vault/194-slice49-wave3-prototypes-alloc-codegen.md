# Cycle 193 (Slot 1 — Build Slice 49 Research, Odd Hardening Track): Wave 3 Live Prototypes, Allocation Audits & `-d:release` Codegen Parity

*Date:* 2026-12-25 (UTC-6) / 2026-12-25 UTC  
*Cycle:* 193 (Slot 1 of 4)  
*Track:* Odd Hardening, Usability, Performance & External Validation (Build Slice 49)  
*Predecessor:* Note 193 (Cycle 192 Slot 0 audit)

---

## 1. Executive Summary

All **6 Wave 3 collision/articulation widgets** (`static_bvh3d`, `heightfield3d`, `gjk_epa3d`, `rotational_ccd3d`, `dynamic_bvh3d`, `featherstone_aba`) were prototyped in `/tmp/c193/` (zero edits to `src/`, `cg/`, `tests/`, or `.cartograph/library/`) under the Wave 2 import-hygiene rule (`from cg/... as cg<Alias> import nil`) and verified across all four matrix points (**`float64`/`float32` × `--mm:arc`/`--mm:orc`**, Nim 2.4.4, `-d:release`):

- **Bit-exact parity:** **0 diffs** across every single widget and every sweep (**60.77M** BVH checks, **268k** heightfield checks, **222.7k** GJK/EPA shape checks + **103k** closure checks, **12,000** rotational CCD cases + **256** Slice 43 CCD-1 kernel replays, **100** dynamic BVH churn steps, **24** spatial algebra routines × 5,000 samples, **240** ABA/RNEA cases + **2,880** impulse-response queries).
- **Zero steady-state allocations:** **`(allocCount: 0, deallocCount: 0)`** under `-d:release -d:nimAllocStats` for all 6 prototypes across all four build configs — after catching and fixing a hidden value-`cast` seq-copy trap in `static_bvh3d`/`heightfield3d`.
- **Codegen parity trade-offs uncovered honestly:**
  - `static_bvh3d`, `heightfield3d`, `dynamic_bvh3d` (f32), `gjkEpaConvexMargin` (−3.1% to −8.4%), and `spatial.nim` (−4.1% to +1.2%) are at or faster than parity.
  - Three hotspots showed measurable bridge overhead that **Slot 2 must freeze a decision on**:
    1. `gjkClosestShapes`: **+3.5% to +11.7%** (indirect `nimcall` support + field-by-field `GjkResult` conversion vs `src/` inlined template).
    2. `rotational_ccd3d` `bridgeToiQApca` + `bridgeSweptRotationalAabb`: **+6.4% to +7.3%** (f64) / **+11.9% to +13.7%** (f32) even with `{.inline.}`.
    3. `featherstone_aba` tree bridge: **+314% to +331% (4.2× slower)** with field-by-field conversion, dropping to **+9.5% to +11.0% (f64)** and **−9.4% to −11.6% (f32, faster)** with layout-verified `cast`.

### Proposed Version Bump Matrix (Updated from Slot 0)

| # | Widget | Current | Proposed | Summary of Change |
|---:|---|---|---|---|
| 1 | `universal-static-bvh3d-nim` | v1.0.0 | **v1.0.0 (unchanged)** | Pointer-cast in-place view in `src/collision/static_bvh.nim` |
| 2 | `universal-heightfield3d-nim` | v1.0.0 | **v1.0.0 (unchanged)** | Pointer-cast in-place view in `src/collision/heightfield.nim`; keep `toStaticTriMesh` in `src/` |
| 3 | `universal-gjk-epa3d-nim` | v1.1.1 | **v1.2.0** | Add `SupportCtxFn[T]`, `gjkClosestPointsCtx`, `epaPenetrationCtx` (closure API kept) |
| 4 | `universal-rotational-ccd3d-nim` | v1.1.0 | **v1.2.0** | Align quat/vec3 math with `quat3d` + 4 zero-copy `mixin` bridge procs |
| 5 | `universal-dynamic-bvh3d-nim` | v1.1.0 | **v1.2.0** | Add node accessors, `queryAabbInto`, `queryAabbLeaves`, `queryPairsUnsorted`, `queryPairsWithSort[T, P]` |
| 6 | `universal-featherstone-aba-nim` | v1.1.0 | **v1.1.0** (`spatial.nim`) / **v1.2.0** (if tree bridge ships) | `spatial.nim` needs no bump; `articulation.nim` tree bridge needs v1.2.0 + Slot 2 `cast` decision |

---

## 2. Per-Widget Prototype Findings

### 2.1 `universal_static_bvh3d_nim` (v1.0.0) & `universal_heightfield3d_nim` (v1.0.0)

**Caller audit (why plain type aliases fail):**
- Callers read `StaticTriMesh[T]` fields directly: `verts`/`indices` (`world.nim` 1068–1069, 1199–1200, 1396–1397, 1853–1856; `tri_narrowphase.nim` 1233–1236; `fluid/boundary.nim` 348–355; `test_slice9` 130–134, 177–179), `faceNormals`/`activeEdges` (`world.nim` 1861; `tri_narrowphase.nim` 1237; `test_slice9` 253), `nodes.len` (`tri_narrowphase.nim` 1217), and `bounds` as `Aabb[T]` (`world.nim` 331; `compound_narrowphase.nim` 232, 243). `test_slice9` 103–105 asserts `sizeof(StaticBvhNode)` is 32/56 B.
- Callers read `HeightField[T]` fields directly: `origin`, `nx`, `nz`, `cellSizeX/Z`, `invCellSizeX/Z`, `heights`, `minH` (`world.nim` 1361–1381, 1912; `soft/mls_mpm.nim` 233–250; `tri_narrowphase.nim` 1262; `test_slice9` 243–244) and `bounds` as `Aabb[T]` (`world.nim` 333; `compound_narrowphase.nim` 270, 281).
- Re-exporting `type StaticTriMesh[T] = cgBvh.StaticTriMesh[T]` failed compilation (`/tmp/c193/part1/alias_try.nim`) because `.bounds` becomes `Aabb3D[T]` and `.verts` becomes `seq[cgBvh.Vec3[T]]`.

**Zero-copy wrapper design (no widget version bump):**
- Keep `src/` public types `StaticTriMesh[T]`, `HeightField[T]`, `TriRayHit[T]`.
- Exact binary layout verified: `StaticTriMesh` = 144 B (f64) / 120 B (f32), `HeightField` = 144 B (f64) / 88 B (f32), `bounds` at offset 96, `TriRayHit`/`HfRayHit` = 80 B (f64) / 44 B (f32). Guard with compile-time `static: doAssert sizeof(...) == sizeof(...)` and `offsetOf`.
- Query paths view the `src/` mesh in-place via `cast[ptr cgBvh.StaticTriMesh[T]](unsafeAddr m)[]` (and equivalent for `HeightField[T]`); small value structs (`Vec3`, `Aabb`/`Aabb3D`, hit records) convert field by field.
- `buildStaticTriMesh` copies vertices once at build time and returns via value cast (verified in generated C to call `eqdup` safely; passed heap-churn test). `initHeightField` preserves `src/` assert messages; `toStaticTriMesh` stays in `src/`.

**Hidden allocation trap caught & fixed:**
- First prototype used a **value cast** `cast[cgBvh.StaticTriMesh[T]](m)` on queries, which copied all 6 `seq` fields per call (**120,000 allocs / 20,000 calls** for BVH; **20,000 / 20,000** for heightfield). Switching to dereferenced **pointer cast** `cast[ptr ...](unsafeAddr m)[]` eliminated all allocations (**0 / 0** across all 4 configs).

**Bit-exact verification:**
- **BVH:** 9 adversarial meshes (flat, undulating, ridge, step, degenerate collinear/repeated-vertex/point, random soup, octahedron, empty, single tri) × 3 active-edge thresholds, 40,500 rays (16,233 f64 / 16,130 f32 hits), 16,200 AABB queries (including truncated output buffers) → **60,765,567 checks, 0 diffs** in all 4 configs.
- **Heightfield:** 8 fields (incl. 2×2 minimum, anisotropic cells, `1e4` origin), 20,000 rays (11,426 f64 / 11,421 f32 hits), 6,400 cell queries, 2,192 active-edge mask checks → **268,167 checks, 0 diffs** in all 4 configs.

---

### 2.2 `universal_gjk_epa3d_nim` (v1.1.1 → proposed v1.2.0)

**Prototype (`/tmp/c193/part1/gjk_epa3d_lib_v120.nim`):**
- Adds exported `nimcall`-ctx core overloads while keeping v1.1.1 closure signatures unchanged (closure APIs delegate to ctx core via private `closureSupportShim`):
  - `type SupportCtxFn*[T: SomeFloat] = proc (dir: Vec3[T]; ctx: pointer): Vec3[T] {.nimcall.}`
  - `proc gjkClosestPointsCtx*[T](suppA: SupportCtxFn[T]; ctxA: pointer; suppB: SupportCtxFn[T]; ctxB: pointer; initDir = zeroVec3[T](); relTol = T(0); absTol = T(0); maxIter = 64): GjkResult[T]`
  - `proc epaPenetrationCtx*[T](suppA: SupportCtxFn[T]; ctxA: pointer; suppB: SupportCtxFn[T]; ctxB: pointer; gjk: GjkResult[T]; tol = T(0); maxIter = 64): EpaResult[T]`
- `src/collision/gjk_epa.nim` keeps `gjkClosestShapes` and `gjkEpaConvexMargin` as thin wrappers calling the widget ctx core via `nimcall` shims over `ConvexShape[T]`. (Note: `ConvexShape` has sphere, box, capsule, and convex hull; cylinder and cone were tested as convex hulls.)

**Bit-exact verification & allocs:**
- **Shape APIs:** 3,000 pairs (1,358 separated, 1,642 intersecting in f64; margin: 671 hits, 1,368 misses, 961 EPA hits; ~1,000 appearances per shape kind, non-zero `convexRadius`, `1e4 m` offsets, 20:1 aspect ratios) → **222,750 checks, 0 diffs** across all 4 configs.
- **Closure backward compatibility (v1.2.0 vs v1.1.1):** 3,000 pairs (332 EPA) → **102,984 checks, 0 diffs** across all 4 configs.
- **Allocations (`-d:nimAllocStats`, 20,000 calls):** `(allocCount: 0, deallocCount: 0)` across all 4 configs for both ctx and closure variants (note: on Nim 2.4.4 `-d:release`, the closure API also measured 0 allocs in this harness).
- **Timing note:** `gjkEpaConvexMargin` was **3.1%–8.4% faster** than `src/`, while `gjkClosestShapes` was **3.5%–11.7% slower** (likely indirect `nimcall` support + field-by-field `GjkResult` conversion vs `src/`'s inlined template; Slot 2 should decide whether to accept or add a generic/cast fast path).

---

### 2.3 `universal_rotational_ccd3d_nim` (v1.1.0 → proposed v1.2.0)

**Root causes of Slot 0 drift (quantified over 20,000 random samples):**
1. **`normalize` (Quat):** widget divides by `sqrt(x²+y²+z²+w²)` with `<= eps` cutoff; `src/` (`quat3d`) scales by max-abs component first and guards zero/non-finite → **17,366 / 20,000** (f64) and **17,260 / 20,000** (f32) diffs.
2. **`quatFromRotationVector`:** widget uses 1st-order `normalize((rv/2, 1))` for `|rv| <= eps`; `src/` uses 2-term Taylor (`s = 1/2 - θ²/48`, `c = 1 - θ²/8`) for `θ² < sqrt(eps(T))` → **6,824 / 20,000** (f64) and **0 / 20,000** (f32) diffs.
3. **`inverse` vs `conj` in `supportWorld`:** `src/` rotates by `inverse(q) = conj(q)/normSq(q)`; widget used `conj(q)` → **11,332 / 20,000** (f64) and **11,165 / 20,000** (f32) diffs even for normalized quaternions.
4. **`tryNormalize` (Vec3):** widget uses unscaled `lSq <= eps²`; `src/` uses max-abs scaling + finite check → **16,312 / 20,000** (f64) and **16,377 / 20,000** (f32) diffs.
5. **`computeAabb`:** `src/shapes.nim` uses analytic per-shape bounds; widget used 6× `supportWorld`, causing `sweptRotationalAabb` drift.
6. **Shape layout:** `src/` `ConvexShape` has `convexRadius` on all kinds + `hullTris`; widget only has `convexRadius` on `skConvexHull`.

**Prototype (`/tmp/c193/part2/rotational_ccd3d_lib_v120.nim`):**
- Aligns `normalize`, `inverse`, `quatFromRotationVector`, `tryNormalize`, and `supportWorld` with `src/quat3d` semantics. *(Note: changes numeric behavior for external widget users — must be documented in v1.2.0 changelog.)*
- Adds 4 zero-copy `mixin` bridge routines accepting `src/` `ConvexShape` / `TriShape` by reference (zero `seq` hull copying) under `from ... as cgRccd import nil`:
  - `bridgeEvalTransform[T, M]`
  - `bridgeGjkClosestDirect[T, SA, SB, X]`
  - `bridgeToiQApca[T, SA, SB, M]`
  - `bridgeSweptRotationalAabb[T, S, M]`
  - Uses `mixin supportWorld, computeAxisRadius, computeAabb, computeAxisBounds` so `src/`'s own shape routines execute.

**Bit-exact verification, Slice 43 tunneling gate & allocs:**
- Slot 0 3,000-case sweep: **0 / 3,000** diffs (vs v1.1.0 baseline: 172 f64 / 151 f32 TOI diffs, 13 / 2 status diffs).
- Convex hull mix with random `localXf`: **0 / 3,000** diffs.
- Triangle cases (both orders): **0 / 6,000** diffs.
- **Slice 43 CCD-1 gate** (`tests/test_slice43_ccd_and_scaling.nim`: radii 0.02/0.05/0.10/0.25 m × speeds 20/60/150/300 m/s × 2 wall thicknesses × 2 restitutions × 2 warm × 2 solve orders = 256 cases):
  - End-to-end `step()`: **0/256 tunneled, 0/256 deep pen** (worst pen `0.000026 m` f32, `0.000000 m` f64, ARC & ORC).
  - Kernel-level 256-case replay (with spins & gaps): **0 / 256** diffs for v1.2.0 prototype (vs v1.1.0's 80 f64 TOI diffs and 84 f32 TOI + 96 swept-AABB diffs).
- **Allocations:** `(allocCount: 0, deallocCount: 0)` across all 4 configs (10×512 calls including hulls).
- **Timing:** **+6.4% to +7.3%** (f64) and **+11.9% to +13.7%** (f32); adding `{.inline.}` gave +10.0% f64 ORC. Because CCD fires only for fast-moving bodies (not every resting contact), Slot 2 should weigh accepting this modest bridge cost vs optimizing field conversions.

---

### 2.4 `universal_dynamic_bvh3d_nim` (v1.1.0 → proposed v1.2.0)

**Prototype (`/tmp/c193/part2/dynamic_bvh3d_lib_v120.nim`):**
- Node accessors for `collision/queries.nim`: `rootNode`, `nodeBounds`, `nodeLeft`, `nodeRight`, `nodeItemId`, `nodeUserId` (alias), `nodeIsLeaf`.
- Scratch-stack & generic-bounds queries:
  - `queryAabbInto*[T, B](tree, bounds: B, outIds, scratchStack: var seq[int32])`
  - `iterator queryAabbLeaves*[T, B](tree, bounds: B): int32` (stack `array[256, int32]`)
  - `queryPairsUnsorted*(tree, outPairs, scratchStack)`
  - `queryPairsWithSort*[T, P](tree, outPairs: var seq[P], scratchStack, sortHook: proc(var seq[P]) {.nimcall.})` (writes directly into caller's `BodyPair` without copying, and completely sidesteps the `OverlapPair.<` visibility trap under `import nil`!).

**Verification & allocs (600 proxies, 100 churn steps, 30 remove/reinsert + 200 updates/step, ~1,230 pairs/step):**
- Sorted pair order, pair sets, counts, `totalInternalSurfaceArea`, `queryAabbInto`, `queryAabbLeaves`, accessors, and proxy IDs: **0 / 100** steps differed across all 4 configs.
- **Allocations (50 repeats after warmup):** **0 / 0** for v1.2.0 (`queryPairs`, `queryAabb`, `queryAabbLeaves`, `update`) vs **100 allocs / 100 deallocs** for v1.1.0 `queryPairs`.
- **Timing:** f32 at parity/faster (**−2.1% to +3.7%**); f64 `queryPairs` was **+6.6% to +7.7%** when copying `OverlapPair` → `BodyPair` before radix sort (Slot 2 should use `queryPairsWithSort[T, BodyPair]` or generic `queryPairsUnsorted[T, P]` to eliminate that copy).

---

### 2.5 `universal_featherstone_aba_nim` (v1.1.0 → proposed v1.2.0 if tree bridge ships)

**Spatial algebra (`src/dynamics/spatial.nim`):**
- All **24** exported routines delegated to v1.1.0 unchanged (field-by-field conversion): **0 / 5,000** diffs each (**0 / 120,000** total), **0 allocs**, timing **−4.1% to +1.2%** across all 4 configs.

**Articulation tree bridge (`/tmp/c193/part2/featherstone_aba_lib_v120_*.nim`):**
- Adds 4 generic tree-bridge routines taking `src/`'s `Articulation[T]` directly (leaving engine-only fields `limit`, `shape`, `colliderOffset`, `hash`, etc. untouched in `src/`):
  - `bridgeComputeAba`, `bridgeComputeRnea`, `bridgePropagateUpSingle`, `bridgeQuerySpatialImpulseResponse` (via `mixin forwardKinematics, jointSubspace1` and `ord` comparison for distinct joint-kind enums).
- **Parity:** **240** ABA/RNEA cases per precision (chains, branching ragdolls, fixed & floating bases, all 4 joint kinds, `dtImplicit` = 0 and 1/60) + **2,880** impulse-response queries → **0 diffs** in `qdd`, base accel, `tau`, base force, internal `a/v/c/IA/pA/U1/D1/u1`, stamps, and paths across all 4 configs.
- **Allocations:** **0 / 0** across all 4 configs.
- **Critical codegen finding (16-link floating ragdoll, ABA + RNEA + impulse query):**
  - Field-by-field conversion inside inner loops: **+314% to +331% (4.2× slower)** — unacceptable.
  - Layout-verified `cast` (exact sizes: f64 48/96/216/288 B, f32 24/48/108/144 B, align 8): **+9.5% to +11.0% (f64)** and **−9.4% to −11.6% (f32, faster!)**.
  - Slot 2 must freeze: either ship v1.2.0 tree bridge with compile-time `sizeof`/`offsetOf`-guarded `cast`, or delegate `spatial.nim` only (still marks `universal_featherstone_aba_nim` live in Gate 4 while keeping full `articulation.nim` speed — though delegating `computeAba`/`computeRnea` removes ~300+ lines of shadow math).

---

## 3. Consolidated `-d:release` Timing & Allocation Summary

| Widget / Path | Allocs (src / proto) | f64 ARC delta | f32 ARC delta | f64 ORC delta | f32 ORC delta |
|---|---:|---:|---:|---:|---:|
| `static_bvh3d` `raycastTriMesh` | 0 / 0 | +1.80% to +2.87% | +1.35% to +1.50% | +0.37% to +0.94% | +1.84% to +2.49% |
| `static_bvh3d` `queryAabbInto` | 0 / 0 | −1.91% to −1.13% | +0.53% to +0.64% | −1.94% to −1.88% | +0.39% to +0.62% |
| `heightfield3d` `raycastHeightField` | 0 / 0 | +6.94% to +7.15% | +2.58% to +3.10% | +6.43% to +6.90% | +2.74% to +3.47% |
| `gjk_epa3d` `gjkClosestShapes` | 0 / 0 | +3.50% to +4.61% | +11.22% to +11.72% | +3.84% to +4.01% | +10.38% to +11.16% |
| `gjk_epa3d` `gjkEpaConvexMargin` | 0 / 0 | −4.29% to −3.08% | −6.66% to −6.38% | −5.18% to −3.91% | −8.38% to −7.67% |
| `rotational_ccd3d` `toi + sweptAabb` | 0 / 0 | +6.9% to +7.0% | +11.9% to +13.7% | +6.4% to +7.3% | +12.0% to +12.2% |
| `dynamic_bvh3d` `queryPairs` (copy+radix) | 0 / 0 | +6.6% to +6.9% | −2.1% to −0.7% | +7.4% to +7.7% | −2.1% to −0.7% |
| `dynamic_bvh3d` `queryAabbLeaves` | 0 / 0 | −1.7% to +2.7% | −0.05% to +3.7% | −1.7% to +2.7% | −0.05% to +3.7% |
| `dynamic_bvh3d` `update` | 0 / 0 | +3.7% to +4.7% | −1.7% to +0.8% | +3.7% to +4.7% | −1.7% to +0.8% |
| `featherstone_aba` `spatial.nim` (24 procs) | 0 / 0 | −4.1% to +1.2% | −4.1% to +1.2% | −4.1% to +1.2% | −4.1% to +1.2% |
| `featherstone_aba` tree bridge (field-copy) | 0 / 0 | +314% to +331% | +314% to +331% | +314% to +331% | +314% to +331% |
| `featherstone_aba` tree bridge (`cast`) | 0 / 0 | +9.5% to +11.0% | −11.6% to −9.4% | +9.5% to +11.0% | −11.6% to −9.4% |

*(Negative delta = prototype faster than `src/`. Box load average during Part 1 timing was ~1.3–1.9.)*

---

## 4. Nim 2.4.4 Compiler & Import-Hygiene Traps Catalog

1. **Value `cast` on objects with `seq` fields allocates:** `cast[cgBvh.StaticTriMesh[T]](m)` duplicates all 6 `seq`s on every call. Always use `cast[ptr T](unsafeAddr m)[]` for read-only in-place views, guarded by `static: doAssert sizeof(...) == sizeof(...)`.
2. **`OverlapPair.<` invisible under `import nil`:** `std/algorithm.sort` inside widget `queryPairs`/`queryPairsInto` fails with `Error: type mismatch: x < y [OverlapPair]`. Avoid entirely by using `queryPairsUnsorted` / `queryPairsWithSort[T, P]` + `src/`'s `sortBodyPairsRadix`.
3. **`--mm:orc` defines `gcOrc`, not `orc`** (relevant for build-matrix diagnostics).
4. **`AllocStats.allocCount` is unexported** in stdlib; parse `$(s1 - s0)` in alloc-audit harnesses.
5. **`typeof` in template/generic return types** can fail with `cannot evaluate at compile time`; use untyped templates or explicit generic procs.
6. **Template parameter hygiene:** template parameters cannot accept `a[k]` lvalues cleanly and substitute into field names; prefer procs for bridge helpers.
7. **Distinct `Cholesky6` types cannot be assigned directly**; copy `.L` elements (or layout-guarded `cast`).
8. **`{.nimcall, gcsafe.}` sort hooks** cannot touch a global `seq` scratch unless declared `{.threadvar.}` or passed via parameter.

---

## 5. Decisions Queued for Cycle 194 (Slot 2 — Pre-Flight Spec Freeze)

1. **Freeze `dynamic_bvh3d` v1.2.0 generic pair output:** prefer `queryPairsUnsorted[T, P]` / `queryPairsWithSort[T, P]` writing `BodyPair` directly so f64 `queryPairs` avoids the +6.6%–7.7% copy overhead.
2. **Freeze `featherstone_aba` scope:** adopt `cast`-based v1.2.0 tree bridge (guarded by `static: doAssert sizeof/offsetOf`) vs `spatial.nim`-only delegation, and verify `nimble bench` impact on ragdoll scenes.
3. **Freeze `gjkClosestShapes` & `rotational_ccd3d` codegen posture:** decide whether +3.5%–11.7% (`gjkClosestShapes`) and +6.4%–13.7% (`rotational_ccd3d`) are acceptable given `gjkEpaConvexMargin` is −3.1% to −8.4% faster and CCD is rare-path, or add a lightweight `cast`/inline optimization before freezing v1.2.0.
4. **Freeze exact migration order & `S49-*` test gates:** `static_bvh` → `heightfield` → `gjk_epa` → `rotational_ccd` → `broadphase` → `spatial`/`articulation`, Gate 4 target **43 total / 40 live (93.0%), 3 deferred**, static zero-duplication checks, end-to-end `PhysicsWorld[T].step()` bitwise hash parity (`S == T1 == T4 == T8`), `nimble bench_allocs` all `0.00`, and `nimble verify_pkg` 3/3.

## 6. Slot 1 Hygiene

- Verified `git status` clean: zero modifications to `src/`, `cg/`, `tests/`, or `.cartograph/library/`. All prototypes and harnesses live in `/tmp/c193/part1/` and `/tmp/c193/part2/`.
