# Cycle 192 (Slot 0 — Build Slice 49 Research, Odd Hardening Track): Cartograph Shadow-Widget Deduplication Wave 3 Audit (Collision/Articulation) & Final-Wave Scoping

*Date:* 2026-12-25 (UTC-6) / 2026-12-25 UTC  
*Cycle:* 192 (Slot 0 of 4)  
*Track:* Odd Hardening, Usability, Performance & External Validation (Build Slice 49)  
*Predecessors:* Note 185 (Slice 47 Wave 2 audit), Note 188 (Slice 47 Wave 2 build), Note 192 (Slice 48 build)

---

## 1. Triage & Rationale for Build Slice 49

**Current Gate 4 ledger** (`tests/test_slice39_packaging_and_dedup.nim`, Gate 4 suite name: *"all 43 cg/ widgets accounted for; 33 active src/ + 1 bench = 34 live-imported (79.1%), 9 deferred"*):

- `43 total = 33 active src/ + 1 bench = 34 live-imported (79.1%), 9 deferred shadow widgets`.
- The 9 deferred widgets, exactly as listed in `ExpectedDeferred`: `universal_dynamic_bvh3d_nim`, `universal_featherstone_aba_nim`, `universal_fluid_coupling3d_nim`, `universal_gjk_epa3d_nim`, `universal_heightfield3d_nim`, `universal_pbf_fluid3d_nim`, `universal_rheology3d_nim`, `universal_rotational_ccd3d_nim`, `universal_static_bvh3d_nim`.
- None of the 9 is imported anywhere outside `cg/` except the Gate 4 ledger test itself (`grep -rln` over `src/`, `tests/`, `benchmarks/`, `examples/`).

**Other hardening candidates checked:**
- `vault/OPEN_QUESTIONS.md` Hardening Backlog Items 1–4: Items 2 (Slice 41), 3 (Slice 43) and 4 (Slice 45) are `[DONE]`; Item 1 is `[DONE — Slice 39 & Slice 47 Wave 2; Follow-up: 9 deferred shadow widgets]`.
- `grep -rn 'TODO|FIXME' src --include=*.nim`: no matches. Note 192 §4 names two candidates for Cycle 192: the 9 deferred shadow widgets, or aerodynamics hot-path optimization / external validation.
- Slice 48 shipped green (Note 192: 49/49 `nimble test` PASS, 732 `[OK]`, 0 `[FAILED]`; 9/9 examples; `verify_pkg` 3/3). I did not re-run the full suite in Slot 0 (read-only research slot); these are the recorded Slice 48 results.

**Decision:** Build Slice 49 = **Cartograph Shadow-Widget Deduplication Wave 3 (Collision/Articulation)**, covering **6 of the 9** deferred widgets: `static_bvh3d`, `heightfield3d`, `gjk_epa3d`, `rotational_ccd3d`, `dynamic_bvh3d`, `featherstone_aba`. The **3 fluid monoliths** (`rheology3d`, `pbf_fluid3d`, `fluid_coupling3d`) are deferred to a **Wave 4 (final fluid wave)** in the next odd hardening slice. This matches the Wave 3 / Wave 4 split already recorded in Notes 185 and 187.

Why not all 9 in Slice 49 (evidence in §2):
1. `pbf_fluid3d`: the widget's `PbfFluidSystem[T]` has **22** fields vs **65** in `src/nim_physics/fluid/pbf_solver.nim` (43 src-only fields: thermal, wetting, cavitation, species, soot, fouling, bed...); `PbfConfig` 28 vs 56; `PbfScratch` 61 vs 173. The widget has **0** references to `parallel`/`pool`, while `pbf_solver.nim` has **105** lines mentioning `ForkJoinPool`/`parallel`. Widget `step` vs src `step` token similarity is **0.075**. Only 29 of 137 widget routines are token-identical to a same-named src routine.
2. `fluid_coupling3d`: **1** of 80 widget routines is token-identical to a same-named routine (`packSaWarmKey`) anywhere in the fluid `src/` files; 41 widget names map only after stripping an `Fc` prefix, and 70 have no src counterpart at all (e.g. `DeformableSurfaceBinding`, `buildDeformableSurfaceBinding`, `applyCanonicalBarycentricReactions`). `src/` coupling is built around engine types (`FluidRigidCoupler[T]`, `PhysicsWorld[T]`, `SoftBody[T]`).
3. `rheology3d`: closest of the three (176 of 196 widget routines token-identical to `fluid/rheology.nim`), but it has **real semantic drift** that a wholesale swap would silently change: `symMat3FromPrincipal` differed from the widget in **889/1500** unit-quaternion and **1295/1500** non-unit-quaternion random samples (`f64`), and in **1500/1500** for both in `f32` (probe `/tmp/c192/p_rheo.nim`, release, ORC); `hasParticipatingP1` differed in **1000/3000** samples (widget requires `extinctionBeta > 0`; src also accepts `absorptionKappa`, `scatteringSigma`, or `wsgg.nAbsBands > 0`). Five src APIs take `Vec3` where the widget takes scalar components (`evalBoussinesqAccel`, `evalMarangoniStressTensor`, `accumInterfacialCssTensor`, `evalTripleLineYoungForce`, `solveImplicitDarcyForchheimer`). Rheology is feasible, but it belongs with the fluid wave where `pbf_solver.nim` (which imports `./rheology`) is handled, so the fluid dependency chain is migrated together.

Expected Gate 4 after Wave 3 (Slice 49): **43 total = 39 active src/ + 1 bench = 40 live-imported (93.0%), 3 deferred**. After Wave 4: **43/43 (100%)**, subject to Wave 4 proving honest dedup for the fluid monoliths (see §5).

---

## 2. Full 9-Widget Audit

Method (all read-only, scripts kept in `/tmp/c192/`, nothing written into the repo):
- **LOC** = `wc -l`.
- **Exported symbols** = regex count of top-level `proc/func/template/iterator/converter` names ending in `*`, exported type declarations, and exported fields/consts/enum values.
- **Routine body comparison** = every top-level routine body extracted, comments stripped, `func`→`proc`, whitespace collapsed, widget-local type names renamed to src names (`Aabb3D`→`Aabb`, `HfRayHit`→`TriRayHit`, `DynamicBvh3D`→`DynamicBvh`, `OverlapPair`→`BodyPair`, `Aabb3`→`Aabb`, `itemId`→`userId`, `FVec3/FMat3/FQuat`→`Vec3/Mat3/Quat`, `fVec3`→`vec3`, `AbaTree`→`Articulation`, `RheoVec3`→`Vec3`, `PbfVec3`→`Vec3`, `FcVec3`→`Vec3`, ...), then **token-level** `difflib` comparison against the best same-named src routine. "Token-identical" means the token streams are equal, so pure formatting/line-wrapping differences count as identical.
- **Sync check:** for all 9, `cg/universal_*_nim/src/*.nim` is byte-identical (`cmp`) to `.cartograph/library/universal/universal-*-nim/src/*.nim`, and the `cg/` `widget.json` version equals the library version.
- **Dependency check:** every one of the 9 widget `src/` files imports only `std/` modules (`std/math`, `std/algorithm`, `std/fenv`), `widget.json` `tech_stack.dependencies` is `[]`, and no `cg/` import appears. **Zero widget-to-widget imports today**, and the Wave 3 plan keeps it that way (widgets stay self-contained; `heightfield3d` keeps its own copy of `woopRayTri`/`isEdgeActive`, which is allowed by the library notes: "If you need logic from another widget, copy it into src/ directly").

### 2.1 Summary table

| # | Widget (`cg/` dir) | Lib version | `cg/` LOC | `src/` counterpart | `src/` LOC | Widget routines token-identical / total | Exported routines cg / src | Tier | Slice 49? |
|---:|---|---:|---:|---|---:|---|---|---|---|
| 1 | `universal_static_bvh3d_nim` | v1.0.0 | 526 | `collision/static_bvh.nim` | 591 | 12 / 22 (3 "different" are parameter-grouping only; 7 are widget-internal `Vec3`/`Aabb3D` helpers) | 16 / 6 | **Direct Upgrade & Re-export** (nominal `Aabb3D`→`Aabb` boundary conversion) | Yes |
| 2 | `universal_heightfield3d_nim` | v1.0.0 | 355 | `collision/heightfield.nim` | 347 | 8 / 18 (all 8 shared routines identical; 10 widget-internal helpers) | 17 / 8 | **Direct Upgrade & Re-export**; keep `toStaticTriMesh` in `src/` | Yes |
| 3 | `universal_gjk_epa3d_nim` | v1.1.1 | 606 | `collision/gjk_epa.nim` | 868 | 9 / 21 (1 differs only by `epsilon(T)` vs `eps[T]()`, same value; 11 widget-internal helpers) | 11 / 4 | **Generic/Callback-Decoupled Upgrade** (add `nimcall` ctx core) | Yes |
| 4 | `universal_rotational_ccd3d_nim` | v1.1.0 | 736 | `collision/rotational_ccd.nim` | 635 | 12 / 16 src-shared identical; helper math differs | 36 / 10 | **Upgrade for bit-exact math + generic shape/motion bridge** | Yes (highest risk) |
| 5 | `universal_dynamic_bvh3d_nim` | v1.1.0 | 451 | `collision/broadphase.nim` | 492 | 15 / 26 (tree ops identical; queries differ by scratch/sort) | 24 / 21 | **Upgrade** (node accessors, scratch queries, radix-sort hook) | Yes |
| 6 | `universal_featherstone_aba_nim` | v1.1.0 | 1076 | `dynamics/spatial.nim` (225) + `dynamics/articulation.nim` (1452) | 1677 | spatial algebra identical modulo formatting; articulation core diverged | 58 / 20 + 34 | **Split/Scope-Bounded**: spatial algebra + ABA passes via generic tree bridge; engine-only articulation APIs stay in `src/` | Yes (scope-bounded) |
| 7 | `universal_rheology3d_nim` | v1.19.0 | 5121 | `fluid/rheology.nim` | 5416 | 176 / 196 | 187 / 187 | Upgrade + adapter (semantic drift in 2+ routines) | **No — Wave 4** |
| 8 | `universal_pbf_fluid3d_nim` | v1.20.0 | 4717 | `fluid/pbf_solver.nim` | 9330 | 29 / 137 | 110 / 114 | Split/Scope-Bounded (parallel + multiphysics monolith) | **No — Wave 4** |
| 9 | `universal_fluid_coupling3d_nim` | v1.21.0 | 2224 | `fluid/fluid_coupling.nim` (795) + `fluid_multiphysics.nim` (1266) + `multiphysics_world.nim` (8884) | 10945 | 1 / 80 by exact name | 78 / 6 + 10 + 80 | Split/Scope-Bounded (renamed helper collection) | **No — Wave 4** |

Exported-symbol counts include widget-internal math helpers (`vec3`, `dot`, `cross`, ...) that the widgets export because they are self-contained; that is why widget exported-routine counts exceed the `src/` counts for the collision widgets.

### 2.2 Per-widget findings

**1. `universal_static_bvh3d_nim` v1.0.0 → `collision/static_bvh.nim`**
- Shared routines token-identical: `axisComp`, `boxHalfArea`, `buildStaticTriMesh`, `computeActiveEdges`, `emptyMax`, `emptyMin`, `fixupInternalEdgeNormal`, `isEdgeActiveAgainstNeighbor`, `maxVec3`, `minVec3`, `queryAabbInto`, `raycastTriMesh`.
- `buildNodeRecursive`, `rayAabbHit`, `woopRayTriangle`: the only token differences are parameter grouping (`origin, dir, v0, v1, v2: Vec3[T]` vs `origin, dir: Vec3[T]; v0, v1, v2: Vec3[T]`) — semantically identical.
- Type drift: widget `Aabb3D[T]` vs src `Aabb[T]` (`StaticTriMesh.bounds`, `queryAabbInto` argument). `StaticBvhNode` fields identical (`bmin`, `bmax`, `leftOrFirst`, `count`).
- `src/` has no extra public API beyond the widget's.
- Plan: reuse v1.0.0 if boundary conversion `Aabb[T]` ↔ `Aabb3D[T]` is bit-exact and zero-cost (Slot 1 probe); otherwise minor bump adding a generic `queryAabbInto[T, B]`. `StaticTriMesh[T]` cannot be a plain alias if its `bounds` field type changes the public layout — decide in Slot 1 whether `src/` keeps its own `StaticTriMesh` and copies arrays (build-time only, not per-step) or re-exports the widget type plus converters.

**2. `universal_heightfield3d_nim` v1.0.0 → `collision/heightfield.nim`**
- All 8 shared routines token-identical: `activeEdgeMaskAt`, `cellTriNormal`, `cellTriangles`, `initHeightField`, `queryAabbCells`, `raycastHeightField`, `testCellRay`, `vertexAt`.
- Type drift: widget `Aabb3D`/`HfRayHit` vs src `Aabb`/`TriRayHit` (same fields).
- `src/` imports `./static_bvh` and reuses its `woopRayTriangle`, `isEdgeActiveAgainstNeighbor`, `ActiveEdge*`; the widget carries private copies (`woopRayTri`, `isEdgeActive`). `src/` adds `toStaticTriMesh`, which returns `StaticTriMesh[T]` — it stays in `src/`.
- Plan: `src/collision/heightfield.nim` becomes a thin delegating wrapper over the widget (qualified `from ... import nil`), keeping `toStaticTriMesh`. Because `heightfield.nim` currently depends on `static_bvh.nim`, migrate `static_bvh3d` first.

**3. `universal_gjk_epa3d_nim` v1.1.1 → `collision/gjk_epa.nim`**
- Core identical: `closestOnSegment`, `closestOnTetrahedron`, `closestOnTriangle`, `epaPenetration`, `fromVec64`, `gjkClosestPoints`, `makeFaceCCW`, `makeFaceOutward`, `toVec64`. `pointOutsidePlane` differs only by `let e = epsilon(T)` vs calling `eps[T]()` (which is `epsilon(T)`, `src/nim_physics/math/scalar.nim`).
- **Probe (`/tmp/c192/p_gjk.nim`, release, ORC):** 2000 random box–box pairs, closure support API: GJK `distance` differs in **0/2000** (`f64`) and **0/2000** (`f32`); iteration count differs 0/2000; EPA `depth`/`normal.x` differs in **0/839** (`f64`) and **0/840** (`f32`) intersecting cases.
- `src/` enhancements since extraction: `src/` refactored the core onto `nimcall` context callbacks (`SupportCtxFn[T] = proc (dir; ctx: pointer) {.nimcall.}`, `gjkClosestPointsCtx`, `epaPenetrationCtx`, `queryMinkowskiCtx`, `queryMinkowski64Ctx`, `closureSupportShim`, `shapeCoreSupportShim`, `shapeOuterSupportShim`) and added `gjkEpaConvexMargin` (Jolt two-stage convex margin, local-origin shift) and `gjkClosestShapes` (zero-closure GJK over `ConvexShape`). Hot callers use the shape APIs: `gjkClosestShapes` in `compound_narrowphase.nim:43`, `world.nim:924/1351/1463/1470`; `gjkEpaConvexMargin` in `analytic.nim:452`, `soft/coupling.nim:123`.
- Plan: bump widget to **v1.2.0** adding exported `nimcall`-ctx core overloads (`gjkClosestPointsCtx`/`epaPenetrationCtx` taking `proc (dir; ctx: pointer) {.nimcall.}`), keep the closure API for backward compatibility. `src/` keeps `gjkEpaConvexMargin`/`gjkClosestShapes` as engine wrappers calling the widget ctx core through `nimcall` shims that know `ConvexShape`. Slot 1 must measure `allocCount` (the Slot 0 `getOccupiedMem` deltas were inconclusive: ORC showed 20480 B for the src closure API and 0 B for the widget, ARC showed 0 B for both).

**4. `universal_rotational_ccd3d_nim` v1.1.0 → `collision/rotational_ccd.nim`** (highest risk)
- Token-identical: `closestOnSegmentDirect`, `closestOnTetrahedronDirect`, `closestOnTriangleDirect`, `gjkClosestDirect`, `maxV3`, `minV3`, `toiQApca`, and (modulo formatting/semicolons) `supportLocal`, `sweptRotationalAabb`, `pointOutsidePlaneDirect`.
- **Structural drift:** widget `ConvexShape[T]` has `convexRadius` **only in the `skConvexHull` branch**; src `ConvexShape[T]` (`collision/shapes.nim`) has `convexRadius` as a common field for all kinds, plus `hullTris`.
- **Math drift (probe `/tmp/c192/p_rccd.nim`, release, ARC and ORC identical):** `rotate(inverse(q), d)` (src `supportWorld` for `TriShape`, line 71) vs `rotate(conj(q), d)` (widget) differs in **1143/2000** (`f64`) and **1102/2000** (`f32`) samples of normalized quaternions, because src `inverse` divides by `normSq(q)` (`quat3d_lib.nim:73–78`). `evalTransform` differs in **1255/2000** (`f64`) and **1239/2000** (`f32`); src uses `quat3d`'s max-abs-scaled `normalize` and Taylor-series small-angle `quatFromRotationVector`, the widget uses `sqrt`-norm `normalize` and a `ang <= eps` branch.
- **End-to-end probe (`/tmp/c192/p_toi.nim`, 3000 random sphere/box/capsule pairs, shapes converted field-by-field):**

| Metric | `f64` | `f32` |
|---|---:|---:|
| `toiQApca` `toi` differs | 172 / 3000 | 151 / 3000 |
| `toiQApca` `status` differs | 13 / 3000 | 2 / 3000 |
| `toiQApca` `normal` differs | 164 / 3000 | 166 / 3000 |
| `sweptRotationalAabb` differs | 848 / 3000 | 872 / 3000 |
| `gjkClosestDirect` distance or iterations differ | 1579 / 3000 | 1957 / 3000 |
| `evalTransform` rotation differs | 2349 / 3000 | 2276 / 3000 |
| `computeAxisRadius` differs | 0 / 3000 | 0 / 3000 |
| `innerRadius` differs | 0 / 3000 | 0 / 3000 |

- **Generic binding trap (compile probe `/tmp/c192/p_generic.nim`):** calling widget `toiQApca` with src `ConvexShape[float64]` and widget `RigidMotion` fails: `rotational_ccd3d_lib.nim(634, 55) Error: type mismatch ... computeAxisRadius(sA, mA.localXf, mA.rot0, uA)`. The widget generics resolve `supportWorld`/`computeAxisRadius` to the widget's own nominal `ConvexShape`/`Transform`/`Quat`, so src types cannot be passed directly, and per-call conversion would copy `seq` hull vertices (allocation).
- Plan: bump to **v1.2.0**: (a) align `evalTransform`/`quatFromRotationVector`/`normalize` with `quat3d` semantics and decide `inverse` vs `conj` (changing widget numerics is a behavior change for external widget users — acceptable in a minor bump only if documented; alternatively add src-parity overloads); (b) add a duck-typed generic bridge (e.g. `mixin` support/axis hooks or a callback-struct) so src `ConvexShape`/`Transform`/`RigidMotion`/`Aabb` are used without conversion. If Slot 1 shows bit-exact parity cannot be reached without unacceptable churn, fall back to delegating only the token-identical leaf routines and keep `toiQApca` in `src/` — but the widget must still be genuinely used, not imported as a token gesture.

**5. `universal_dynamic_bvh3d_nim` v1.1.0 → `collision/broadphase.nim`**
- Token-identical tree ops: `allocNode`, `fatBounds`, `freeNode`, `growPool`, `insert`, `isLeaf`, `nodePoolLen`, `queryLeafRange`, `refitUpwards`, `remove`, `rotateNode`, `totalInternalSurfaceArea`, `update`; `insertLeaf`/`removeLeaf` differ only by line wrapping.
- Naming drift: widget `DynamicBvh3D`/`OverlapPair`/`Aabb3`/node field `itemId` vs src `DynamicBvh`/`BodyPair`/`Aabb`/`userId`.
- `src/` enhancements: scratch-stack overloads of `queryAabb`/`queryPairs`, `queryAabbLeaves` iterator (stack `array[256, int32]`), `sortBodyPairsRadix` (via already-live `universal_radix_sort64_nim`), and node accessors `rootNode`, `nodeBounds`, `nodeLeft`, `nodeRight`, `nodeUserId`, `nodeIsLeaf` used by `collision/queries.nim` (lines 89–184) for raycasts. Widget `BvhNode` is private, so accessors are required. Widget `queryPairs` allocates a local `newSeqOfCap` stack and finishes with `outPairs.sort()`.
- **Probe (`/tmp/c192/p_dbvh.nim`, 500 proxies):** pair count **1867 = 1867**, identical order **true**, `totalInternalSurfaceArea` equal **true**, for both `f64` and `f32`, ARC and ORC.
- **Operator-visibility trap:** with the Wave 2 hygiene rule `from cg/... as cgB import nil`, widget `queryPairs` failed to compile: `algorithm.nim(423, 15) ... Error: type mismatch ... x < y [x: OverlapPair]`. `std/algorithm.sort` resolves `<` at the instantiation site, so the caller must also import the widget's `<` for `OverlapPair` (fixed in the probe with `import nil, `<``).
- Plan: bump to **v1.2.0** adding node accessors, scratch-stack query overloads, and a caller-supplied sort hook (or leave sorting to `src/` radix sort after an unsorted leaf-range extraction). Keep `RaycastHit` and radix sorting in `src/`.

**6. `universal_featherstone_aba_nim` v1.1.0 → `dynamics/spatial.nim` + `dynamics/articulation.nim`**
- Spatial algebra (`spatial.nim`, 20 exported routines): identical modulo formatting and helper names (`fVec3`→`vec3`, `fMat3FromCols`→`mat3FromColumns`, `abaEps`→`eps`), e.g. `compose`, `applyMotion`, `applyForce`, `crossMotion`, `crossForce`, `solveSpd3`, `factorSpd6`, `solveChol6`, `transformInertiaToParent`, `rigidBodySpatialInertia`.
- Articulation: widget `AbaTree[T]` lacks src `handle`, `alive`, `impVisited`; widget `AbaLinkDef[T]` lacks `limit`, `hasCollider`, `shape`, `colliderOffset`, `friction`, `restitution`, `selfCollide`. src diverged: `addLink` adds a root `parent == -1` assert and limit default; `forwardKinematics` factors `jointTransformAndQuat`; `applyImpulseFullTree` delegates to `applyImpulseInternal`; src adds joint-impulse, limit, collider, hash, and full-tree query APIs (`applyJointImpulse1/3`, `evalSphericalLimits`, `hashArticulation`, `queryFullTreeImpulseResponse`, ...).
- `computeAba`, `computeRnea`, `propagateUpSingle` differ from src only by the parameter name `tree` vs `art` (token similarity 0.98).
- Widget quaternion `normalize` uses `sqrt(n2)` with an `abaEps` cutoff; src uses `quat3d` scaled normalize — relevant if articulation integration is delegated.
- Plan: **Split/Scope-Bounded.** `spatial.nim` delegates spatial algebra to the widget (converter or generic-vector bridge, zero-copy). For `articulation.nim`, Slot 1 evaluates a generic tree bridge (`computeAba[Tree]`-style, since `computeAba`/`computeRnea` only touch common fields) vs delegating only spatial primitives. Engine-only articulation features stay in `src/`. Proposed bump **v1.2.0** only if the generic bridge is needed.

**7. `universal_rheology3d_nim` v1.19.0 → `fluid/rheology.nim`** (Wave 4)
- 176/196 token-identical; 18 differ; 2 widget-private names absent in src (`quatToColsF64`, `solveAnisoDarcyF64Core` ↔ src `solveAnisoDarcyForchheimerF64Core`).
- Real drift: `symMat3FromPrincipal` (widget builds columns in `float64` via `quatToColsF64`; src treats `q2 <= 1e-24` as identity and uses `normalize(q)` + `toMat3`), `hasParticipatingP1` (probe numbers in §1), plus signature drift from scalar components to `Vec3` in 5 APIs. Many other "different" defaults differ only by constructor spelling (`Vec3[T](x: ...)` vs `vec3(...)`, `Quat[T](...)` vs `identityQuat[T]()`).

**8. `universal_pbf_fluid3d_nim` v1.20.0 → `fluid/pbf_solver.nim`** (Wave 4)
- Field counts above (§1). 362 widget symbol names: 224 exist verbatim in `src/`, 42 more match after stripping a `Pbf` prefix, 96 have no counterpart. Widget is serial (no pool); src is parallel and multiphysics-integrated.

**9. `universal_fluid_coupling3d_nim` v1.21.0 → `fluid/fluid_coupling.nim` + multiphysics files** (Wave 4)
- 174 widget symbol names: 63 verbatim in `src/`, 41 `Fc`-prefix matches, 70 unmapped. It is a helper collection (Akinci deformable surface binding, reaction reduction, thermal/radiative/Darcy/acoustic helpers) while `src/` coupling is engine-typed.

---

## 3. Architecture & Cartograph Compliance

- **Zero widget-to-widget imports:** verified for all 9 (only `std/` imports; empty dependency lists). Wave 3 upgrades must not add `cg/` imports inside widgets; duplicated helper math inside each widget stays.
- **Import hygiene:** Wave 2 Trap #1 reproduced — `import cg/universal_rotational_ccd3d_nim/src/rotational_ccd3d_lib as cgR` produced `Error: ambiguous call` between `vec3.vec3` and `rotational_ccd3d_lib.vec3`. All Wave 3 migrations must use `from cg/universal_<name>_nim/src/<lib> as cg<Alias> import nil`, **plus explicit operator imports where a widget generic needs them** (new Trap: `<` for `OverlapPair`).
- **`0.00` allocs/step:** risks are (a) GJK closure environments vs `nimcall` ctx, (b) dynamic BVH widget queries allocating local stacks and comparison sort, (c) per-call shape conversion copying `seq` hull vertices for rotational CCD, (d) ABA converter copies (value objects only, fine). Gate: `nimble bench_allocs` must stay all `0.00`.
- **Bit-exact determinism:** rotational CCD is the known breaker (status differs in 13/3000 `f64` cases). Static BVH, heightfield, GJK/EPA core, dynamic BVH pairs, and spatial algebra look equivalent but must be proven by live probes in Slot 1 across `f64`/`f32` and ARC/ORC, with end-to-end `PhysicsWorld[T].step()` hashes `S==T1==T4==T8`.
- **`nimble verify_pkg`:** widget upgrades land in `cg/` which is installed via `installDirs = @["nim_physics", "cg"]`; no packaging change expected. Gate: 3/3 modes.
- **Cartograph rules:** `cartograph notes --language nim --domain universal` restates self-contained widgets, `std/unittest`, `func` for pure procs, no `echo`, no global state. `cartograph rules` lists the global Nim rules file; no project rules are initialized. `cartograph status`: 43 installed, 0 outdated, 0 modified. Its `unused_widgets` list includes Wave 2 widgets that `src/` does import, so it reflects Cartograph trail usage, not the Gate 4 ledger. Departments: only `woodworking`, not relevant to Nim physics. Library domains: `modeling`, `modeling-sendcutsend-dfm-python`, `universal` (43 Nim widgets).

### Proposed version bump plan (to be frozen in Slot 2)

| Widget | Now | Proposed | Reason |
|---|---|---|---|
| `universal-static-bvh3d-nim` | v1.0.0 | v1.0.0 or v1.1.0 | only if generic/AABB bridge needed |
| `universal-heightfield3d-nim` | v1.0.0 | v1.0.0 or v1.1.0 | only if generic/AABB bridge needed |
| `universal-gjk-epa3d-nim` | v1.1.1 | v1.2.0 | `nimcall` ctx core overloads |
| `universal-rotational-ccd3d-nim` | v1.1.0 | v1.2.0 | src-parity quaternion math + generic shape/motion bridge |
| `universal-dynamic-bvh3d-nim` | v1.1.0 | v1.2.0 | node accessors, scratch queries, sort hook |
| `universal-featherstone-aba-nim` | v1.1.0 | v1.1.0 or v1.2.0 | generic tree/vector bridge if needed |

### Risk / trap list
1. **R1** Namespace collision of widget `vec3`/`Vec3` under plain `import ... as` (reproduced).
2. **R2** Rotational CCD bit-exactness: `inverse` vs `conj`, scaled vs `sqrt` normalize, small-angle `quatFromRotationVector` (measured).
3. **R3** Rotational CCD nominal-type binding in generics; conversion would copy hull `seq`s (compile failure reproduced).
4. **R4** Rotational CCD `ConvexShape` layout: `convexRadius` hull-only in widget vs common field in src.
5. **R5** Dynamic BVH `<` operator not visible under `import nil` (reproduced).
6. **R6** Dynamic BVH private nodes require accessors; widget queries allocate local stacks.
7. **R7** GJK src core is `nimcall`-ctx; delegating to the closure API may reintroduce closure allocation (needs `allocCount`).
8. **R8** Nominal `Aabb` vs `Aabb3D`/`Aabb3`, `TriRayHit` vs `HfRayHit`, `BodyPair` vs `OverlapPair` at public API boundaries.
9. **R9** ABA `Articulation`/`ArtLinkDef` extra fields; widget quaternion normalize differs from `quat3d`.
10. **R10** Gate 4 counts a widget as live if any `src/` file mentions `cg/<widget>/src/`; a token import without removing shadow bodies would inflate the ledger. Slice 49 tests must statically assert shadow bodies are gone (as `S47-1` did).

---

## 4. Research Plan for Cycle 193 (Slot 1 — Live Prototypes, Alloc & Codegen Probes)

1. **static_bvh3d + heightfield3d:** prototype boundary conversion / generic AABB; verify bit-exact `buildStaticTriMesh`, `raycastTriMesh`, `queryAabbInto`, `raycastHeightField`, `activeEdgeMaskAt` on adversarial meshes (degenerate tris, coplanar neighbors, grazing rays) in `f64`/`f32`, ARC/ORC; decide alias vs wrapper for `StaticTriMesh`/`HeightField`.
2. **gjk_epa3d:** prototype `nimcall` ctx overloads; compare `gjkEpaConvexMargin`/`gjkClosestShapes` outputs bit-exactly including convex-radius margins and far-origin (1e4 m) cases; measure `allocCount` with `-d:nimAllocStats`.
3. **rotational_ccd3d:** prototype src-parity quaternion math and a `mixin`/callback generic bridge accepting src `ConvexShape`; rerun the 3000-case sweep plus hull and triangle cases; target 0 diffs in `toi`, `status`, `normal`, swept AABB; check CCD tunneling gates from Slice 43 (0/256).
4. **dynamic_bvh3d:** prototype accessors + scratch queries + radix-sort hook; verify identical pair sets and order under insert/remove/update churn; `allocCount` 0 in steady state.
5. **featherstone_aba:** prototype `spatial.nim` delegation and a generic `computeAba`/`computeRnea` tree bridge; compare ABA accelerations, RNEA torques, impulse responses bit-exactly on ragdoll scenes.
6. Record codegen parity (`-d:release` timings) for hot paths and write `vault/194-*`.

## 5. Research Plan for Cycle 194 (Slot 2 — Pre-Flight Spec Freeze)

- Freeze per-widget version bumps, exact new widget APIs, and file-by-file `src/` migration order (`static_bvh` → `heightfield` → `gjk_epa` → `rotational_ccd` → `broadphase` → `spatial`/`articulation`).
- Freeze Gate 4 target **43 total / 40 live (93.0%), 3 deferred**, and the `S49-*` test plan (static zero-duplication, per-widget adversarial sweeps, end-to-end `step()` determinism, alloc audit).
- Record the Wave 4 (fluid) entry criteria: honest dedup requires either widget upgrades that absorb src multiphysics/parallel structure or a documented split; no token imports.

## 6. Slot 0 Hygiene

- No edits to `src/`, `cg/`, `tests/`, or `.cartograph/library/`. All probes and scripts live in `/tmp/c192/`.
