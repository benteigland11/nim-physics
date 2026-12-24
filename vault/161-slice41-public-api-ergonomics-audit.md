# 161 — Slice 41 Research (Slot 0): Public API Ergonomics, Contact Events, Overlap Queries, Runnable `examples/` & README Quickstart

**Cycle:** 160 (Slot 0 — Hardening & Usability Track, Odd Build Slice 41)  
**Date:** 2026-12-24  
**Backlog Item:** Hardening & Usability Backlog #2 (*Public API ergonomics, runnable `examples/`, and README quickstart*)

---

## 1. Quantitative Audit of Current Public API Friction

A full export audit of `src/nim_physics/dynamics/world.nim` (3,668 lines, 47 exported procs/types), `arena.nim` (329 lines), `collision/queries.nim` (736 lines), `dynamics/contact_cache.nim` (119 lines), `tests/` (41 test files), `examples/`, and `README.md` reveals six concrete usability gaps:

1. **Zero handle-based body getters or setters on `PhysicsWorld[T]`:**
   - `world.nim` exposes `createBody`, `createStaticTriMeshBody`, `createHeightFieldBody`, `createCompoundBody`, `destroyBody`, `bodyCount`, `wakeBody`, `applyForce`, and `applyImpulse`.
   - It exposes **no** `isBodyAlive`, `bodyPos`, `bodyRot`, `bodyTransform`, `bodyLinVel`, `bodyAngVel`, `bodyType`, `bodyMass`, `bodyUserData`, `isBodySleeping`, `setBodyPos`, `setBodyRot`, `setBodyTransform`, `setBodyLinVel`, `setBodyAngVel`, `setBodyUserData`, `applyTorque`, or `applyAngularImpulse`.
   - **Measured leak in `tests/`:** Over **200 lines** across `tests/` (grep hit the 200-line cap: `arena.states` 84+, `arena.sims` 56+, `arena.denseIndex` 41+, `arena.getSim` 13+, `arena.getState` 4+, `arena.metas` 2+) reach directly into `w.arena` internals just to read or move a body. Worse, mutating `w.arena.getSim(h).pos` or `.rot` directly silently desynchronizes `invInertiaWorld` and the persistent `DynamicBvh[T]` proxy AABB.
2. **Verbose body construction:**
   - Creating a simple floor or dynamic box currently requires composing `defaultBodyDef(boxShape(...), kind = ..., pos = ..., mass = ...)` and mutating fields before calling `w.createBody(def)`. There are no concise top-level constructors (`createBoxBody`, `createSphereBody`, `createCapsuleBody`, `createStaticBox`).
3. **No public contact list or contact event stream:**
   - `w.scratch.contacts` holds internal `SolverContact[T]` entries indexed by **mutable dense indices** (`bodyA, bodyB: int32`) rather than stable `BodyHandle`s.
   - `w.scratch.contacts` includes **speculative contacts** (`sep0 > 0` with `normalImpulse == 0`) that never physically touched.
   - `w.cache` (`ContactCache[T]`) keys persistent warm-start manifolds by `makePairKey(ia, ib, clusterId)` using dense indices. Because `destroyBody` performs O(1) swap-remove (`world.nim:369–391`), dense-index keys **cannot** be reused for `Begin`/`End` contact event diffing without risking silent pair aliasing when a body is destroyed.
4. **Zero world overlap queries:**
   - `world.nim` exposes `raycast`, `sweepShape`, and `sweepShapeRotational`, covering all 4 collider kinds (`ckConvex`, `ckTriMesh`, `ckHeightField`, `ckCompound`), but exposes **no** `overlapAabb`, `overlapPoint`, or `overlapShape` (nor zero-allocation `*Into` variants).
5. **No `examples/` directory and no `nimble examples` task:**
   - `examples/` does not exist yet. New users have no copy-pasteable runnable scenes for falling boxes, a box stack, a 7-link ragdoll, or a 3D fluid dam break.
6. **Stale `README.md` without a quickstart:**
   - `README.md` still reports `32 validated Cartograph widgets`, `33 test files (68 suites, 578 tests)`, and `vault/ Research notes (001–131)` (current reality: 37 Cartograph widgets, 41 test files / 612 `[OK]`, 160+ notes) and lacks a concise runnable quickstart snippet.

---

## 2. Reference-Engine Design Synthesis (Verified Primary Docs)

| Dimension | Box2D v3 (Catto 2024, `group__events.html`) | Jolt Physics (Rouwe 2022–2025, `BodyInterface`, `NarrowPhaseQuery`) | Rapier3D (Dimforge 2024, `scene_queries`) | Adopted Design for `nim-physics` Slice 41 |
|---|---|---|---|---|
| **Body handle API** | `b2Body_GetPosition`, `b2Body_SetTransform`, etc. on generational `b2BodyId`; hides internal arena & updates broadphase | `BodyInterface` facade over `BodyID` handles; hides hot/cold body storage | `RigidBodySet[handle]` with typed handle getters/setters | Top-level handle procs on `PhysicsWorld[T]`; setters maintain `invInertiaWorld`, `DynamicBvh` proxy, and island wake state; stale handles are safe no-ops / return `false` |
| **Contact events** | Post-step buffered event arrays (`b2ContactEvents`: `beginEvents`, `endEvents`, `hitEvents`) — safe for multithreaded stepping & post-step world mutation | `ContactListener` callbacks during step (requires thread-safe user code, no world mutation) | `EventHandler` / `ChannelEventCollector` emitting `ContactEvent::Started` / `Stopped` + `ContactForceEvent` | **Box2D v3 buffered post-step arrays** on `PhysicsWorld[T]`: `contactEvents(w)` with `beginEvents`, `persistEvents`, `endEvents`, `hitEvents`; 100% deterministic across `step()` and `stepParallel()` and safe for user world mutation after `step()` |
| **Speculative contact filtering** | Distinguishes broadphase/speculative pairs from physical touch | Separate contact validation | Narrowphase touching flag | Touch predicate: `sep0 <= touchEps or normalImpulse > 0` across manifold points; purely speculative non-touching pairs never fire `Begin`/`Persist`/`Hit` |
| **Overlap queries** | `b2World_OverlapAABB`, `b2World_OverlapShape` | `NarrowPhaseQuery::CollidePoint`, `CollideShape` | `QueryPipeline::intersections_with_point`, `intersections_with_shape`, `colliders_with_aabb_intersecting_aabb` | `overlapAabb`, `overlapPoint`, `overlapShape` + zero-alloc `*Into` overloads reusing `w.bvh`, supporting all 4 `ColliderKind`s (`ckConvex`, `ckCompound`, `ckTriMesh`, `ckHeightField`) with deterministic handle-sorted output |

---

## 3. Architectural Subtleties & Traps to Prove in Slot 1

### Trap 1 — Swap-Remove Safe, Zero-Alloc Contact Event Diffing
- Key active touching pairs by canonical **64-bit packed `BodyHandle` pairs**:
  `packHandle(h) = (uint64(h.index) shl 32) or uint64(h.gen)`, canonicalized so `keyA <= keyB`.
- At the end of both `step()` and `stepParallel()`, build `currActivePairs` from `w.scratch.contacts`, filtering out purely speculative non-touching contacts, aggregating multi-cluster pairs (e.g., compound/trimesh/heightfield generating multiple `SolverContact` rows for the same `(handleA, handleB)`) into one canonical entry per body pair (summing `totalNormalImpulse`, taking `maxPenetration`, keeping the deepest/strongest representative point & normal).
- Sort `currActivePairs` by `(keyA, keyB)` (in-place, zero heap allocs on pre-reserved scratch), then perform an $O(N+M)$ two-pointer merge against `prevActivePairs`:
  - Only in `curr` $\implies$ emit `ContactBeginEvent` (and `ContactHitEvent` if `approachSpeed >= hitEventThreshold` or `totalNormalImpulse > 0` above threshold).
  - In both `prev` and `curr` $\implies$ emit `ContactPersistEvent` (and `ContactHitEvent` on high-speed re-impact if threshold exceeded).
  - Only in `prev` $\implies$ emit `ContactEndEvent` (including when a body was destroyed via `destroyBody` between steps — the stale handle is reported cleanly without aliasing the swap-moved body).
- Swap `prevActivePairs` and `currActivePairs` in $O(1)$. Pre-reserve all event buffers inside `reserveScratch` so steady-state stepping stays at **`0.00` Allocs/step** under `nimble bench_allocs`.

### Trap 2 — Sleeping Resting Bodies Must Not Spuriously Emit `End`
- Verified in `world.nim:2850–2905`: `refreshBroadphase` and `evalNarrowPairMulti` still run for overlapping sleeping pairs, so sleeping contacts remain in `w.scratch.contacts`.
- However, sleeping pairs are skipped during velocity solving, so a resting body with tiny positive Baumgarte separation (`sep0 = +1e-5 m`) could have `normalImpulse == 0` when asleep.
- **Slot 1 verification target:** Test a box settling to sleep under `enableSleeping = true` for 300 steps; confirm `Begin` fires once on touchdown, `Persist` continues cleanly through sleep transition, and **zero spurious `End` / `Begin` chatter** occurs while asleep.

### Trap 3 — Handle Setters Must Keep BVH & Inertia Tensor Coherent
- `setBodyPos(w, h, pos)`, `setBodyRot(w, h, rot)`, `setBodyTransform(w, h, pos, rot)`:
  1. Check `dIdx = w.arena.denseIndex(h)`; return `false` (or no-op) if stale.
  2. Update `sim.pos` / `sim.rot` (normalizing `rot`).
  3. Call `updateWorldInertia(w.arena.sims[dIdx])`.
  4. Recompute `computeBodyAabb(w, dIdx)` (inflated by `speculativeMargin` for dynamic bodies, matching `step()`) and update `w.bvh.update(meta.proxyId, ab, disp)`.
  5. If dynamic, call `w.wakeIslandOf(dIdx)`.
- `setBodyLinVel`, `setBodyAngVel`, `applyTorque`, `applyAngularImpulse`: wake island when dynamic and non-zero.
- Confirm that calling `setBodyPos` followed immediately by `raycast` or `overlapPoint` (without calling `step()`) sees the body at its **new** position.

### Trap 4 — Exact Narrowphase Overlap Queries Across All 4 Collider Kinds
- `overlapAabb(w, aabb, ignoreBody)` / `overlapAabbInto`: BVH `queryAabb` + exact `overlaps(aabb, computeBodyAabb(w, idx))` + deterministic sort by `(handle.index, handle.gen)`.
- `overlapPoint(w, point, ignoreBody)` / `overlapPointInto`: BVH point-AABB query + exact containment:
  - `ckConvex`: analytical local-space test for sphere (`|p| <= r`), box (`|p.x| <= hx and |p.y| <= hy and |p.z| <= hz`), capsule (segment distance `<= r`), and GJK point-vs-hull distance (`<= 0`) for convex hulls.
  - `ckCompound`: iterate child convex shapes with child world transform, returning `subShapeIdx`.
  - `ckTriMesh` / `ckHeightField`: surface proximity test (triangle distance `<= surfaceTol`) or heightfield column test (`y <= sampleHeight(x, z)` within domain) — exact semantics to be frozen in Slot 1.
- `overlapShape(w, shape, xf, ignoreBody)` / `overlapShapeInto`: BVH shape-AABB query + exact GJK/analytic narrowphase for `ckConvex` / `ckCompound` and BVH/cell triangle-vs-convex tests for `ckTriMesh` / `ckHeightField`.

---

## 4. Cartograph Audit (Slot 0)

- **Link & Departments:** Verified `.cartograph/departments` and `.cartograph/library` symlinks are intact. Only `woodworking` exists in `.cartograph/departments/` (no physics department).
- **Widget Library Search:** Searched all 37 Nim widgets in `.cartograph/library/universal/*-nim` (`rg -L -i "contact|event|overlap|query|ragdoll|world|api|example|dam"`). Existing collision widgets (`universal-dynamic-bvh3d-nim`, `universal-gjk-epa3d-nim`, `universal-contact-manifold3d-nim`, `universal-static-bvh3d-nim`, `universal-heightfield3d-nim`) cover low-level primitives, but **no existing widget** implements a zero-allocation, swap-remove-safe double-buffered sorted-merge pair-event tracker (`Begin` / `Persist` / `End` / `Hit`).
- **Planned Slice 41 Extraction Candidate:** Evaluate extracting **`universal-pair-events-nim`** (or `universal-contact-events-nim`) — a generic, zero-dependency, zero-allocation double-buffered sorted-merge `(uint64, uint64)` pair-event diff engine (`Begin`, `Persist`, `End`, `Hit`) — live-imported directly by `src/nim_physics/dynamics/world.nim` via `cg/` with zero shadow duplication (bringing Gate 4 ledger to 38 total / 20 live-imported).

---

## 5. Planned Runnable `examples/` & `README.md` Quickstart

Four standalone, zero-dependency runnable examples in `examples/` (plus `task examples` in `nim_physics.nimble`):
1. `examples/falling_boxes.nim` — 5 dynamic boxes dropped onto a static floor using the new handle constructors/getters, printing `ContactBeginEvent`/`ContactHitEvent` and demonstrating `overlapAabb`/`overlapPoint`.
2. `examples/box_stack.nim` — 10-box vertical stack settling to sleep (`enableSleeping = true`), verifying stack height retention, `isBodySleeping`, `activeContacts`, and `raycast`.
3. `examples/ragdoll.nim` — 7-link articulated ragdoll dropped onto a floor + step, reporting link positions, contact counts, and energy settling.
4. `examples/fluid_dam_break.nim` — 3D XPBD-PBF dam break (`PbfFluidSystem[float64]`) inside an Akinci boundary tank, reporting wave-front progression, max speed, and particle conservation.

`README.md` updates:
- Refresh stale counts (41+ test suites, 37+ Cartograph widgets, vault notes, Slice 39–41 status).
- Add a concise (~25-line) Quickstart showing `nimble install`, `import nim_physics`, `initWorld`, `createStaticBox`, `createBoxBody`, `step`, `bodyPos`, `contactEvents`, and `overlapAabb`, plus a link to `examples/` and `nimble examples`.

---

## 6. Next Steps (Slots 1–3)

- **Cycle 161 (Slot 1):** Prototype and benchmark the handle API, `universal-pair-events-nim` double-buffered sorted-merge contact event tracker (including speculative filtering, multi-cluster dedup, `destroyBody` mid-contact, and sleeping-island stability), and exact `overlapAabb`/`overlapPoint`/`overlapShape` across all 4 collider kinds in `vault/prototypes/cycle161_slice41_api_proto.nim` under `f64`/`f32` and `ARC`/`ORC` with `0 B` steady-state allocations.
- **Cycle 162 (Slot 2):** Freeze exact API signatures, module layout, Cartograph widget spec, all 4 example outputs, and the adversarial + E2E `step()` test matrix.
- **Cycle 163 (Slot 3 — Build Slice 41):** Implement, extract & validate Cartograph widget, land all 4 `examples/` + `nimble examples` + `README.md` quickstart, and verify `nimble test`, `nimble bench_allocs`, `nimble examples`, and `nimble verify_pkg`.
