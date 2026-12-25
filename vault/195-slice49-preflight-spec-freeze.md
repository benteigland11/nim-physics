# Cycle 194 (Slot 2 — Build Slice 49 Pre-Flight Spec Freeze, Odd Hardening Track): Wave 3 Cartograph Deduplication Blueprint & S49 Verification Gates

*Date:* 2026-12-25 (UTC-6) / 2026-12-25 UTC  
*Cycle:* 194 (Slot 2 of 4 — Pre-Flight Spec Freeze)  
*Track:* Odd Hardening, Usability, Performance & External Validation (Build Slice 49)  
*Predecessors:* Note 193 (Cycle 192 Slot 0 audit), Note 194 (Cycle 193 Slot 1 live prototypes, allocs & codegen)

---

## 1. Executive Summary & Frozen Decisions

All four open codegen and architectural decisions queued by Slot 1 (Note 194 §5) were resolved with live `-d:release` probes in `/tmp/c194/` across all four configs (**`float64`/`float32` × `--mm:arc`/`--mm:orc`**, Nim 2.4.4) with zero edits to `src/`, `cg/`, `tests/`, or `.cartograph/library/`:

| # | Decision | Frozen Choice | Empirical Slot 2 Evidence (`/tmp/c194/`) |
|---:|---|---|---|
| 1 | `universal-dynamic-bvh3d-nim` pair output | **Bump v1.1.0 → v1.2.0** adding generic `queryLeafRangeInto*[T: SomeFloat; P]` + `queryPairsUnsortedInto*[T: SomeFloat; P]` writing directly into `seq[BodyPair]` (plus node accessors, `queryAabbInto[T, B]`, `queryAabbLeaves[T, B]`, `queryPairsWithSort[T, P]`). | `d1_bvh.nim` (N=1,024, 330 pairs, 300 reps × 5 trials): cut f64 delta from **+6.6%..+7.7%** down to **+1.08% ARC / +1.03% ORC** (f32 **+2.36% ARC / +1.03% ORC**), 0 diffs, 0 allocs; directly powers parallel workers `world.nim:5476` & `xpbd.nim:324` without copying or triggering `OverlapPair.<` under `import nil`. |
| 2 | `universal-featherstone-aba-nim` scope | **Bump v1.1.0 → v1.2.0** shipping **full delegation**: `spatial.nim` (all 24 procs) AND `articulation.nim` (`computeAba`, `computeRnea`, `propagateUpSingle`, `querySpatialImpulseResponse`) via layout-guarded `cast` tree bridge (`static: doAssert sizeof/offsetOf`). | `p_aba_perf.nim` (16-link floating ragdoll, ABA+RNEA+impulse, 2,000 ops × 15 medians): **f32 −8.34% ARC / −8.70% ORC (faster)**, **f64 +10.25% ARC / +10.93% ORC** (+1.07 µs/op). Tested `unsafeAddr tree.links[i]` (`+10.62% f64 / −9.06% f32`), proving the f64 delta is GCC 288 B vs 144 B `SpatialMat` inlining, not struct copying. Removes ~350+ LOC of shadow ABA/RNEA/impulse math + ~180 LOC in `spatial.nim`, 0 diffs, 0 allocs. |
| 3 | `gjkClosestShapes` & `rotational_ccd3d` codegen posture | **`universal-gjk-epa3d-nim` v1.2.0:** `SupportCtxFn[T]` + `gjkClosestPointsCtx` / `epaPenetrationCtx` (closure API kept) + layout-guarded `cast[GjkResult[T]]` in `src/collision/gjk_epa.nim`. **`universal-rotational-ccd3d-nim` v1.2.0:** `quat3d`/`vec3` numeric alignment + 4 zero-copy `mixin` bridges. | `d3_gjk.nim` (500 box-capsule pairs × 80 reps): `cast[GjkResult[T]]` trims ~0.5–1.0% (**+3.06% ARC / +3.85% ORC f64**, **+10.16% ARC / +10.60% ORC f32**, 0 diffs). `gjkClosestShapes` has only 5 callers (`world.nim:924/1351/1463/1470`, `compound_narrowphase.nim:43`), while hot-path `gjkEpaConvexMargin` is **−3.1%..−8.4% faster**. Rotational CCD is rare-path (+6.4%..+13.7%, 0/256 Slice 43 tunneling, 0/12,000 diffs, 0 allocs). |
| 4 | `static_bvh3d` & `heightfield3d` versions | **Keep both at v1.0.0 unchanged.** Delegate via compile-time `sizeof`/`offsetOf`-guarded **pointer-cast** in-place views (`cast[ptr ...](unsafeAddr m)[]`); NEVER value-cast objects with `seq` fields. Keep `toStaticTriMesh` in `src/collision/heightfield.nim`. | Slot 1 verified 0/60.77M BVH diffs, 0/268k heightfield diffs, 0 allocs across all 4 configs (catching & eliminating the 6-seq/call value-cast allocation trap). |

**Target Gate 4 Ledger after Slice 49:** **43 total** = **39 active `src/`** + **1 `bench`** = **40 live-imported (93.0%)**, **3 deferred** (Wave 4 fluid trio: `universal_fluid_coupling3d_nim`, `universal_pbf_fluid3d_nim`, `universal_rheology3d_nim`).  
**Estimated shadow-code removal:** ~2,800–3,200 LOC out of 4,610 LOC across the 7 target `src/` files (`static_bvh.nim` 591, `heightfield.nim` 347, `gjk_epa.nim` 868, `rotational_ccd.nim` 635, `broadphase.nim` 492, `spatial.nim` 225, `articulation.nim` 1,452).

---

## 2. Frozen Cartograph Widget Manifest (Cycle 195 / Build Slice 49)

All 6 widgets live in `.cartograph/library/universal/` (CLI `cartograph 0.9.0`). Workflow for each bumped widget:
`cartograph fork <widget-id>` → edit `src/` + add v1.2.0 unit tests in `tests/` + bump `widget.json` version to `1.2.0` + update `changelog.json` → `cartograph validate ./<widget>` → `cartograph checkin ./<widget>` → `cartograph install <widget-id> --force` into `cg/`. Never edit `.cartograph/library/` directly.

| # | Widget ID | Current | Target | Exact v1.2.0 Public Additions / Changes |
|---:|---|---|---|---|
| 1 | `universal-static-bvh3d-nim` | `1.0.0` | **`1.0.0` (reuse)** | None. Already installed in `cg/universal_static_bvh3d_nim/`. |
| 2 | `universal-heightfield3d-nim` | `1.0.0` | **`1.0.0` (reuse)** | None. Already installed in `cg/universal_heightfield3d_nim/`. |
| 3 | `universal-gjk-epa3d-nim` | `1.1.1` | **`1.2.0`** | Export `SupportCtxFn*[T: SomeFloat] = proc (dir: Vec3[T]; ctx: pointer): Vec3[T] {.nimcall.}`, `gjkClosestPointsCtx*[T]`, `epaPenetrationCtx*[T]`. Keep v1.1.1 closure APIs `gjkClosestPoints` / `epaPenetration` delegating via private `closureSupportShim`. |
| 4 | `universal-rotational-ccd3d-nim` | `1.1.0` | **`1.2.0`** | Align `normalize` (max-abs scaled + finite guard), `inverse` (`conj/normSq` in `supportWorld`), `quatFromRotationVector` (2-term Taylor for `θ² < sqrt(eps)`), and `tryNormalize` with `quat3d`/`vec3` semantics (**document numeric alignment in changelog**). Export 4 zero-copy `mixin` bridges: `bridgeEvalTransform[T, M]`, `bridgeGjkClosestDirect[T, SA, SB, X]`, `bridgeToiQApca[T, SA, SB, M]`, `bridgeSweptRotationalAabb[T, S, M]`. |
| 5 | `universal-dynamic-bvh3d-nim` | `1.1.0` | **`1.2.0`** | Export node accessors (`rootNode`, `nodeBounds`, `nodeLeft`, `nodeRight`, `nodeItemId`, `nodeUserId`, `nodeIsLeaf`), `queryAabbInto*[T, B]`, `iterator queryAabbLeaves*[T, B]`, `queryLeafRangeInto*[T, P]`, `queryPairsUnsorted*[T]`, `queryPairsUnsortedInto*[T, P]`, `queryPairsInto*[T]`, `PairSortHook*[P]`, `queryPairsWithSort*[T, P]`. |
| 6 | `universal-featherstone-aba-nim` | `1.1.0` | **`1.2.0`** | Export 4 layout-verified `cast` tree-bridge procs (`bridgeComputeAba[T, Tree]`, `bridgeComputeRnea[T, Tree]`, `bridgePropagateUpSingle[T, Tree]`, `bridgeQuerySpatialImpulseResponse[T, Tree]`) using `mixin forwardKinematics, jointSubspace1` and `ord(link.jointKind)` dispatch. Keep all v1.1.0 spatial algebra & standalone `ArticulationTree` APIs intact. |

*(Reference prototypes verified in `/tmp/c193/` and `/tmp/c194/`.)*

---

## 3. Frozen File-by-File Migration Order & Hygiene Rules

Execute in exact dependency order, running targeted `nimble test` suites after each step so any regression is localized immediately:

1. **`src/nim_physics/collision/static_bvh.nim`** → `from cg/universal_static_bvh3d_nim/src/static_bvh3d_lib as cgBvh import nil`
   - Keep public `StaticTriMesh[T]`, `StaticBvhNode[T]`, `TriRayHit[T]`.
   - Guard binary layout with `static: doAssert sizeof(StaticTriMesh[T]) == sizeof(cgBvh.StaticTriMesh[T])` and `offsetOf(..., bounds)` / `sizeof(StaticBvhNode[T])` (32 B f32 / 56 B f64).
   - Delegate `buildStaticTriMesh`, `raycastTriMesh`, `queryAabbInto`, `computeActiveEdges` using pointer-cast read-only views `cast[ptr cgBvh.StaticTriMesh[T]](unsafeAddr m)[]` (zero seq duplication).
2. **`src/nim_physics/collision/heightfield.nim`** → `from cg/universal_heightfield3d_nim/src/heightfield3d_lib as cgHf import nil`
   - Keep public `HeightField[T]`, `HfCellQuery`, `HfRayHit[T]`, and engine-specific `toStaticTriMesh`.
   - Guard layout with `static: doAssert sizeof/offsetOf`; delegate `initHeightField` (preserving `src/` assert messages), `heightAt`, `queryAabbCells`, `raycastHeightField`, `cellActiveEdgeMask` via pointer-cast in-place views.
3. **`src/nim_physics/collision/gjk_epa.nim`** → `from cg/universal_gjk_epa3d_nim/src/gjk_epa3d_lib as cgGjk import nil`
   - Keep `GjkResult[T]`, `EpaResult[T]`, `EpaStatus`, `gjkClosestShapes`, `gjkEpaConvexMargin`, and closure `gjkClosestPoints`/`epaPenetration` wrappers.
   - Delegate core GJK/EPA to `cgGjk.gjkClosestPointsCtx` / `cgGjk.epaPenetrationCtx` via `{.nimcall, gcsafe.}` `shapeCoreSupportShim` / `shapeOuterSupportShim`; use `static: doAssert sizeof/offsetOf`-guarded `cast[GjkResult[T]]` in `gjkClosestShapes`.
4. **`src/nim_physics/collision/rotational_ccd.nim`** → `from cg/universal_rotational_ccd3d_nim/src/rotational_ccd3d_lib as cgRccd import nil`
   - Keep public `RigidMotion[T]`, `ToiStatus`, `ToiResult[T]`.
   - Delegate `evalTransform`, `gjkClosestDirect`, `toiQApca`, `sweptRotationalAabb` to `cgRccd.bridge*` (zero hull `seq` copy; resolves `src/`'s `supportWorld`, `computeAxisRadius`, `computeAabb`, `computeAxisBounds` via `mixin`).
   - Run `tests/test_slice13_rotational_ccd.nim` and `tests/test_slice43_ccd_and_scaling.nim` immediately (**0/256 tunneled** gate).
5. **`src/nim_physics/collision/broadphase.nim`** → `from cg/universal_dynamic_bvh3d_nim/src/dynamic_bvh3d_lib as cgDbvh import nil`
   - Keep `ProxyId`, `BodyPair`, `RaycastHit[T]`, `sortBodyPairsRadix`; wrap `DynamicBvh[T]` around `cgDbvh.DynamicBvh3D[T]` (re-exposing `leafCount`, `fatMargin`, `displacementMultiplier`, and node accessors if needed by `collision/queries.nim`).
   - Delegate `insert`, `remove`, `update`, `fatBounds`, `totalInternalSurfaceArea`, `queryAabb` (`queryAabbInto`), `queryAabbLeaves`, `queryLeafRange` (`cgDbvh.queryLeafRangeInto[T, BodyPair]` — powers `world.nim:5476` & `xpbd.nim:324` directly!), and `queryPairs` (`cgDbvh.queryPairsUnsortedInto[T, BodyPair]` + `sortBodyPairsRadix`).
6. **`src/nim_physics/dynamics/spatial.nim` & `src/nim_physics/dynamics/articulation.nim`** → `from cg/universal_featherstone_aba_nim/src/featherstone_aba_lib as cgAba import nil`
   - `spatial.nim`: delegate all 24 exported spatial algebra routines to `cgAba`.
   - `articulation.nim`: add compile-time `static: doAssert sizeof/offsetOf` layout guards for `SpatialVec`, `SpatialTransform`, `SpatialInertia`, `SpatialMat`, `Cholesky6` (f64: 48/96/120/288/288 B, f32: 24/48/60/144/144 B); delegate `computeAba`, `computeRnea`, `propagateUpSingle`, `querySpatialImpulseResponse` to `cgAba.bridge*`. Keep engine-only fields (`limit`, `shape`, `colliderOffset`, `articulationStateHash`, etc.) in `src/`.

**Mandatory Import Hygiene (all 7 files):**
- Exact form: `from cg/<widget>/src/<lib> as cg<Alias> import nil`.
- Zero `../cg/` imports anywhere under `src/`.
- Zero unqualified `import cg/...` that could leak `Vec3`/`Mat3`/`Quat`/`Aabb` operators.

---

## 4. Frozen Verification Gates (`tests/test_slice49_shadow_dedup_wave3.nim` + Repo Gates)

Update Gate 4 in `tests/test_slice39_packaging_and_dedup.nim` from `33 active src/ + 1 bench = 34 live (79.1%), 9 deferred` to **`39 active src/ + 1 bench = 40 live (93.0%), 3 deferred`**.

Ship `tests/test_slice49_shadow_dedup_wave3.nim` covering **7 gates (`S49-1`..`S49-7`)**:

- **S49-1 (Static Zero-Duplication, Import Hygiene & Layout Guards):** Verify all 7 migrated `src/` files use `from cg/<w>/src/<lib> as cg<Alias> import nil`, zero `../cg/` imports, `static: doAssert sizeof` guards present in `static_bvh.nim`, `heightfield.nim`, `gjk_epa.nim`, and `articulation.nim`, and removed shadow implementation markers do not reappear in `src/`.
- **S49-2 (Static BVH & Heightfield Adversarial Sweep — `f32` & `f64`):** Degenerate/collinear/empty/single-tri/random-soup meshes, truncated AABB output buffers, anisotropic heightfields, `1e4 m` far origins, active-edge masks, and `toStaticTriMesh` raycast parity.
- **S49-3 (GJK/EPA Adversarial Sweep — `f32` & `f64`):** All shape kinds (sphere, box, capsule, convex hull), convex-radius margins, 20:1 aspect ratios, `1e4 m` offsets, `gjkClosestShapes` vs `gjkEpaConvexMargin` consistency, and closure backward-compatibility.
- **S49-4 (Rotational CCD Adversarial Sweep — `f32` & `f64`):** Hulls with `localXf`, triangles (both orders), fast spheres `r ∈ {0.02, 0.05, 0.10, 0.25} m` at `v ∈ {20, 60, 150, 300} m/s` vs thin static walls (0 tunneling, bounded penetration).
- **S49-5 (Dynamic BVH Broadphase Churn & Parallel `queryLeafRange` Parity — `f32` & `f64`):** 500-proxy insert/remove/update churn, canonical sorted `BodyPair` determinism, `queryAabbLeaves` == `queryAabb`, and multi-chunk `queryLeafRange` union+sort == single-call `queryPairs`.
- **S49-6 (Featherstone Spatial Algebra & Articulation ABA/RNEA/Impulse Adversarial Sweep — `f32` & `f64`):** Fixed & floating bases, branching ragdolls, all 4 joint kinds (fixed, revolute, prismatic, spherical), `dtImplicit ∈ {0, 1/60}`, RNEA(ABA(q, dq, tau)) == tau within precision tolerance, and impulse-response symmetry/positive-definiteness.
- **S49-7 (End-to-End `PhysicsWorld[T].step()` & `stepParallel(T=1,4,8)` Bitwise Parity — `f32` & `f64`):** Multi-feature world exercising static BVH terrain + heightfield + convex/compound narrowphase + rotational CCD fast sphere + DynamicBvh broadphase + Featherstone articulated ragdoll + soft cloth, verifying bitwise `worldStateHash` parity `S == T1 == T4 == T8` and finite non-penetrating trajectories.

**Full Repo Hard Gates (must all be green before Cycle 195 commit):**
1. `nimble test` — **50/50 suites PASS, 0 `[FAILED]`** (including `test_slice39_packaging_and_dedup` updated Gate 4, `test_slice43_ccd_and_scaling` 0/256 tunneled, `test_slice49_shadow_dedup_wave3`), verified under both `--mm:arc` and `--mm:orc`.
2. `nimble bench_allocs` — **`0.00` allocs/step** on every scene (zero regression from Wave 3 wrappers).
3. `nimble bench` — confirm `bvh_scaling` and `rigid_ragdoll_islands` within noise/budget and bitwise hash parity across `T=1,2,4,8`.
4. `nimble examples` — **9/9 PASS**.
5. `nimble verify_pkg` — **3/3 PASS** (local install, git-URL install, `nimble develop` + external `PhysicsWorld[float64].step()`).

---

## 5. Wave 4 Fluid Trio Entry Criteria (Queued for Next Odd Hardening Slice — Slice 51)

After Slice 49 lands (**40/43 = 93.0% live**), only the 3 fluid monoliths remain deferred:
1. `universal-rheology3d-nim` (176/196 identical; resolve `symMat3FromPrincipal` & `hasParticipatingP1` semantic drift).
2. `universal-pbf-fluid3d-nim` (22 widget fields vs 65 in `src/`, plus pool-parallelism support).
3. `universal-fluid-coupling3d-nim` (1/80 token-identical; align multiphysics coupling boundary).

Wave 4 will require the same bit-exact `f64`/`f32` × `ARC`/`ORC` + `0.00` allocs/step + Martin & Moyce (1952) dam-break validation bar to reach **43/43 (100%) live Cartograph coverage**.
