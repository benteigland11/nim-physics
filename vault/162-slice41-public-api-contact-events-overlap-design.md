# 162 — Slice 41 Research & Design Synthesis (Slot 1): Public Handle API, Zero-Alloc Contact Events, Exact Overlap Queries, Runnable `examples/` & README Quickstart

**Cycle:** 161 (Slot 1 — Research, Synthesis & Vault Building; Odd Hardening Track, Build Slice 41)  
**Date:** 2026-12-24  
**Builds on:** `161-slice41-public-api-ergonomics-audit.md` (Cycle 160, Slot 0)  
**Backlog Item:** Hardening & Usability Backlog #2 (*Public API ergonomics, contact events & overlap queries, runnable `examples/`, and README quickstart*)

---

## 1. Executive Summary & Key Empirical Discoveries

Picking up from Slot 0's audit of `world.nim` / `arena.nim` / `queries.nim` / `contact_cache.nim`, this note synthesizes reference-engine patterns across **Box2D v3**, **Jolt Physics**, **Rapier3D**, **MuJoCo**, and **BepuPhysics v2**, defines the Nim 2.x ARC/ORC generic (`T: SomeFloat`) API design, and reports empirical verification from ephemeral `/tmp` probes compiled on **Nim 2.4.4** under both `--mm:arc` and `--mm:orc` for `float64` and `float32`.

Two **critical empirical catches** emerged during Slot 1 prototyping that would have caused regressions if unverified:

1. **Sleeping-Island Narrowphase Skip Causes Spurious `ContactEndEvent` Without Carry-Forward:**  
   Contrary to Slot 0's initial assumption, `evalNarrowPairMulti` skips sleeping-vs-static and sleeping-vs-sleeping pairs on subsequent steps. A naive diff against `w.scratch.contacts` emitted a **spurious `ContactEndEvent`** immediately after a resting box fell asleep (at `sleepStep = 63` in `f64` / `62` in `f32`, `sep0 = -2.761e-4 m`) and would emit a spurious `Begin` upon waking. Adding a `keepSleepingFn` carry-forward predicate to `PairEventTracker[P].finishFrame` eliminates all sleep/wake chatter (**0 spurious `End`/`Begin` events**) while still firing `End` immediately if a sleeping body is destroyed (`destroyBody`) or teleported away (`setBodyPos` wakes the island).
2. **`std/algorithm.sort` Allocates a Temporary `seq` Under Nim 2.4.4:**  
   `std/algorithm.sort` uses merge sort with an internal `n div 2` temporary `seq`, which would break `nimble bench_allocs` (`0.00` Allocs/step). Replacing it with an **in-place hybrid insertion sort (`n <= 32`) + heapsort (`n > 32`)** in `universal-pair-events-nim` guarantees deterministic $O(N \log N)$ worst-case sorting with **`0 B` steady-state heap delta** across 200 frames x 64 pairs under both `--mm:arc` and `--mm:orc`.

---

## 2. Reference-Engine Comparative Synthesis

| Dimension | Box2D v3 (Catto 2024, `group__events.html`) | Jolt Physics (Rouwe 2022–2025, `ContactListener`, `BodyInterface`, `NarrowPhaseQuery`) | Rapier3D (Dimforge 2024, `ContactEvent`, `QueryPipeline`) | MuJoCo (Todorov et al. 2012, `mjData.contact`) | BepuPhysics v2 (Nordby 2018–2024, `INarrowPhaseCallbacks`) | **Adopted `nim-physics` Slice 41 Design** |
|---|---|---|---|---|---|---|
| **Handle-based body API** | Generational `b2BodyId` with `b2Body_GetPosition`, `b2Body_SetTransform`, etc.; hides arena & updates broadphase | `BodyInterface` facade over `BodyID`; separates locked/unlocked access | `RigidBodySet[handle]` typed handle getters/setters | Flat array indices in `mjModel`/`mjData` | `BodyReference` value handle wrapping `Simulation` + `BodyHandle` | Top-level `BodyHandle` procs on `PhysicsWorld[T]`; setters maintain `invInertiaWorld`, `DynamicBvh` proxy (with `speculativeMargin` for dynamic bodies), and island wake state; stale handles are safe no-ops / return `false` |
| **Contact event delivery** | Post-step buffered arrays (`b2ContactEvents`: `beginEvents`, `endEvents`, `hitEvents`; `b2SensorEvents`) — safe for MT stepping & post-step world mutation | Multi-threaded `ContactListener` callbacks (`OnContactAdded`, `OnContactPersisted`, `OnContactRemoved`) while bodies are locked; no world mutation allowed | `EventHandler` / `ChannelEventCollector` emitting `Started`/`Stopped` + `ContactForceEvent` | Flat post-step array `mjData.contact[0..ncon-1]` (deterministic, inspectable after `mj_step`, no built-in `Begin`/`End` diff) | Inline `INarrowPhaseCallbacks` during narrowphase; optional demo `ContactEvents` collector | **Box2D v3 post-step buffered arrays** (`contactEvents(w)`: `beginEvents`, `persistEvents`, `endEvents`, `hitEvents`) + MuJoCo-style `activeContacts(w)` snapshot; computed in `finishStepPostSolve` so `step()` and `stepParallel()` are 100% bit-identical and user code can freely mutate the world after stepping |
| **Sleeping contact semantics** | Sleeping pairs stay in contact graph; no `End` on sleep, no `Begin` on wake | `OnContactPersisted` only fires for awake pairs; `OnContactRemoved` does **not** fire on sleep | `Stopped` does **not** fire on sleep | Sleeping islands keep cached contacts | Sleeping pairs skip narrowphase; event collector carries state | **Carry-forward sleeping pairs** in `prev`: `End` is never emitted on sleep; `persistEvents` reports **awake** persisting contacts (Jolt semantics); `activeContacts(w)` includes all touching pairs (awake + sleeping); `destroyBody` while asleep emits `End` on next step |
| **Sensors / triggers** | Separate `b2SensorEvents` (`beginEvents`/`endEvents`); no solver impulse, no `Hit` | `Body::SetIsSensor(true)`; runs narrowphase, skips solver response | `ColliderBuilder::sensor(true)`; emits `Started`/`Stopped` with `SENSOR` flag, no solver response | `contype`/`conaffinity` = 0 or margin-only | `AllowContactGeneration` returns false for response or zero-constraint callback | `isSensor: bool = false` on `BodyDef[T]`/`BodySim[T]`: runs narrowphase and emits `Begin`/`Persist`/`End` (with `isSensor: bool` flag on event), skips solver impulse/constraint creation, and never emits `Hit` |
| **Overlap queries & filtering** | `b2World_OverlapAABB`, `b2World_OverlapShape` with `b2QueryFilter(categoryBits, maskBits)` | `NarrowPhaseQuery::CollidePoint`, `CollideShape` with broadphase/object layer filters | `intersections_with_point`, `intersections_with_shape`, `colliders_with_aabb_intersecting_aabb` with `QueryFilter` | `mj_ray` / custom geom distance queries | `Simulation.Sweep` / tree overlap callbacks | `overlapAabb`, `overlapPoint`, `overlapShape` + zero-alloc `*Into` overloads with `QueryFilter(layerMask, ignoreBody, includeSensors)`, supporting all 4 `ColliderKind`s with deterministic handle-sorted output |

---

## 3. Exact Nim 2.x ARC/ORC Generic (`T: SomeFloat`) API Design

### 3.1 Backward-Compatible `BodyDef[T]` Extensions & Handle Getters/Setters

Add three backward-compatible fields to `BodyDef[T]` (and `BodySim[T]`, initialized by `defaultBodyDef` so all 41 existing test suites and Slice 38/40 bitwise hashes remain **100% unchanged**):
- `collisionLayer*: uint32 = 0xFFFF_FFFF'u32`
- `collisionMask*: uint32 = 0xFFFF_FFFF'u32`
- `isSensor*: bool = false`

Collision pair filtering rule (symmetric bitmask, matching Box2D v3 & Rapier3D):
```nim
func layersCollide*(layerA, maskA, layerB, maskB: uint32): bool {.inline.} =
  ((layerA and maskB) != 0'u32) and ((layerB and maskA) != 0'u32)
```
Checked at the top of `evalNarrowPairMulti` (after static/sleeping early-out) so filtered-out pairs cost zero narrowphase work and emit zero contact events.

**Concise Body Constructors** (all return `BodyHandle`, thin wrappers over `createBody(defaultBodyDef(...))`):
- `createStaticBox*[T: SomeFloat](w: var PhysicsWorld[T]; halfExtents, pos: Vec3[T]; rot = identityQuat[T](); friction = T(0.5); restitution = T(0); userData = 0'u64; collisionLayer = 0xFFFF_FFFF'u32; collisionMask = 0xFFFF_FFFF'u32; isSensor = false): BodyHandle`
- `createBoxBody*[T: SomeFloat](w: var PhysicsWorld[T]; halfExtents, pos: Vec3[T]; mass = T(1); kind = btDynamic; rot = identityQuat[T](); linVel = zeroVec3[T](); angVel = zeroVec3[T](); friction = T(0.5); restitution = T(0); userData = 0'u64; ccdEnabled = false; collisionLayer = 0xFFFF_FFFF'u32; collisionMask = 0xFFFF_FFFF'u32; isSensor = false): BodyHandle`
- `createSphereBody*[T: SomeFloat](w: var PhysicsWorld[T]; radius: T; pos: Vec3[T]; mass = T(1); kind = btDynamic; ...): BodyHandle`
- `createCapsuleBody*[T: SomeFloat](w: var PhysicsWorld[T]; halfHeight, radius: T; pos: Vec3[T]; mass = T(1); kind = btDynamic; ...): BodyHandle`

**Handle Getters** (pure `func`s returning safe defaults for stale handles; never panic):
- `isBodyAlive*(w, h): bool`
- `bodyPos*(w, h): Vec3[T]` (stale -> `zeroVec3[T]()`) / `bodyRot*(w, h): Quat[T]` (stale -> `identityQuat[T]()`) / `bodyTransform*(w, h): Transform[T]`
- `bodyLinVel*(w, h): Vec3[T]` / `bodyAngVel*(w, h): Vec3[T]`
- `bodyType*(w, h): BodyType` (stale -> `btStatic`) / `bodyMass*(w, h): T` (static/kinematic/stale -> `T(0)`; dynamic -> `T(1) / invMass`)
- `bodyUserData*(w, h): uint64` / `isBodySleeping*(w, h): bool` / `isBodySensor*(w, h): bool` / `bodyCollisionFilter*(w, h): tuple[layer, mask: uint32]`

**Handle Setters & Force/Impulse Helpers** (return `bool` — `true` if alive, `false` no-op if stale):
- `setBodyPos*(w, h, pos): bool`, `setBodyRot*(w, h, rot): bool` (normalizes `rot`), `setBodyTransform*(w, h, pos, rot): bool`: updates `pos`/`rot`, calls `updateWorldInertia`, recomputes `computeBodyAabb` (inflated by `speculativeMargin` for dynamic bodies), calls `w.bvh.update(proxyId, ab, disp)`, and calls `w.wakeIslandOf(dIdx)` if dynamic.
- `setBodyLinVel*(w, h, vel): bool`, `setBodyAngVel*(w, h, vel): bool`: wakes island if dynamic and velocity is non-zero.
- `setBodyUserData*(w, h, userData): bool`, `setBodyCollisionFilter*(w, h, layer, mask): bool` (wakes island if dynamic).
- `applyTorque*(w, h, torque)`, `applyAngularImpulse*(w, h, angImpulse)` (wakes island if dynamic; applies `invInertiaWorld * angImpulse` to `angVel`).

### 3.2 Zero-Alloc Contact Event Lifecycle (`universal-pair-events-nim`)

**Generic Cartograph Widget (`universal-pair-events-nim` v1.0.0):**
- `PairKey128* = object { a*, b*: uint64 }` with `makeCanonicalKey(a, b)` (`a <= b`)
- `ActivePair*[P] = object { key*: PairKey128; payload*: P }`
- `PairEventBuffers*[P] = object { beginEvents*, persistEvents*, endEvents*: seq[ActivePair[P]] }`
- `PairEventTracker*[P] = object { prev*, curr*, nextPrev*: seq[ActivePair[P]]; events*: PairEventBuffers[P] }`
- `sortActivePairsInPlace*[P](arr: var openArray[ActivePair[P]])`: hybrid insertion sort (`n <= 32`) + heapsort (`n > 32`), **strictly 0 heap allocations**, deterministic $O(N \log N)$ worst-case.
- `finishFrame*[P](t, mergeFn, keepSleepingFn = nil, keepCtx = nil)`:
  1. Sort `t.curr` in-place by `PairKey128`.
  2. Deduplicate adjacent identical keys in-place via `mergeFn(dst, src)` (multi-cluster compound/trimesh/heightfield contacts).
  3. Two-pointer $O(N + M)$ merge of `t.prev` vs `t.curr`:
     - `prev < curr`: if `keepSleepingFn != nil and keepSleepingFn(prev[i].key, keepCtx)`, copy to `nextPrev` (silent carry-forward); else emit to `endEvents`.
     - `prev > curr`: emit to `beginEvents` and copy to `nextPrev`.
     - `prev == curr`: emit to `persistEvents` and copy to `nextPrev`.
  4. `swap(t.prev, t.nextPrev)` in $O(1)$.

**World-Level Contact Event Types & Semantics (`world.nim`):**
- `packHandle(h) = (uint64(h.index) shl 32) or uint64(h.gen)` (canonicalized so `packHandle(bodyA) <= packHandle(bodyB)`; if flipped, `normal` is negated so `normal` always points `bodyA -> bodyB`).
- `ContactEvent*[T: SomeFloat]`: `bodyA*, bodyB*: BodyHandle`, `normal*, point*: Vec3[T]`, `maxPenetration*, totalNormalImpulse*: T`, `pointCount*: uint8`, `isSensor*: bool`.
- `ContactHitEvent*[T: SomeFloat]`: `bodyA*, bodyB*: BodyHandle`, `normal*, point*: Vec3[T]`, `approachSpeed*, totalNormalImpulse*: T` — emitted for non-sensor contacts when `approachSpeed >= w.cfg.hitEventThreshold` (default `T(1.0)` m/s, matching Box2D v3).
- **Touch predicate (speculative filtering):** A manifold point is touching iff `pt.sep0 <= touchEps or pt.normalImpulse > T(0)` (`touchEps = T(1e-4)`). Purely speculative non-touching contacts never fire `Begin`/`Persist`/`Hit`.
- **Zero-copy ARC/ORC accessors:** Expose `contactEvents(w)` / `activeContacts(w)` via `lent` returns (zero `seq` copies under Nim 2.4.4 ARC/ORC) and pre-reserve all buffers in `reserveScratch`, preserving **`0.00` Allocs/step** in `nimble bench_allocs`.
- **Serial == Parallel Determinism:** Running contact event collection inside `finishStepPostSolve(dt)` guarantees **100% bitwise-identical contact events** across `step()` and `stepParallel()`.

### 3.3 Exact Overlap Queries Across All 4 `ColliderKind`s

```nim
type
  QueryFilter* = object
    layerMask*: uint32         ## Bitmask tested against body.collisionLayer (default: 0xFFFF_FFFF'u32)
    ignoreBody*: BodyHandle    ## Optional body handle to exclude (default: InvalidBodyHandle)
    includeSensors*: bool      ## Whether to include isSensor=true bodies (default: true)

  OverlapHit* = object
    body*: BodyHandle
    subShapeIdx*: int32        ## -1 for non-compound; child index for ckCompound
```

Six exported procs (3 ergonomic returning `seq[OverlapHit]` + 3 zero-alloc `*Into` taking `outHits: var seq[OverlapHit]`):
1. **`overlapAabb` / `overlapAabbInto`:** BVH `queryAabb` + `QueryFilter` + exact `overlaps(queryAabb, computeBodyAabb(w, idx))` + in-place deterministic sort by `(body.index, body.gen, subShapeIdx)`.
2. **`overlapPoint` / `overlapPointInto`:** BVH point-AABB query + `QueryFilter` + exact per-collider containment:
   - `ckConvex`: analytical local-space test for `skSphere` (`lengthSq(lp) <= radius^2`), `skBox` (`|lp| <= halfExtents`), `skCapsule` (distance to `[-halfHeight, +halfHeight]` Y-segment `<= capsuleRadius`), and `skConvexHull` (GJK point-sphere `r=0` vs hull).
   - `ckCompound`: test child convex shapes in child world frame, emitting `subShapeIdx = int32(ci)`.
   - `ckTriMesh`: local-space `StaticTriMesh` BVH query with `[lp - surfaceTol, lp + surfaceTol]` + `closestPointOnTriangle` distance `<= surfaceTol`.
   - `ckHeightField`: local-space domain check + cell triangle height interpolation `h(x, z)` testing solid column containment `lp.y <= h(x, z) + surfaceTol and lp.y >= hf.minH - surfaceTol`.
3. **`overlapShape` / `overlapShapeInto`:** World AABB of `(shape, xf)` -> BVH `queryAabb` + `QueryFilter` + exact narrowphase (`gjkClosestShapes` for `ckConvex`, child loop for `ckCompound`, `collideConvexVsTriMesh` for `ckTriMesh`, `collideConvexVsHeightField` for `ckHeightField`).

---

## 4. Empirical Probe Results (Nim 2.4.4, `--mm:arc` & `--mm:orc`, `f64` & `f32`)

Two ephemeral standalone probes (`/tmp/cycle161_slice41_api_proto.nim` and `/tmp/cycle161_slice41_probe2.nim`, deleted after execution so `src/` and `tests/` remained untouched) were compiled against `src/nim_physics` and run under both `--mm:arc` and `--mm:orc`:

| Probe | Target Invariant | `--mm:arc` Result | `--mm:orc` Result |
|---|---|---|---|
| **Naive sleep diff (`f64` & `f32`)** | Measure whether `w.scratch.contacts` drops sleeping pairs | **Caught bug:** `sleepStep = 63 (f64) / 62 (f32)`, `sleepContacts = 1`, `postSleepChatter = 1` spurious `End` (`sep0 = -2.761e-4 m`) | Identical |
| **Sleep-aware carry-forward (`f64` & `f32`)** | Touchdown -> sleep (150 steps) -> `wakeBody` -> `applyImpulse` liftoff | **PASS:** `1 Begin`, `0 End` across sleep, `Persist` (not `Begin`) on wake, `1 End` on liftoff | **PASS** (identical) |
| **`destroyBody` while asleep (`f64` & `f32`)** | Sleeping box destroyed -> `End` fires next step | **PASS:** `End = (floor, box2)` on next step | **PASS** (identical) |
| **`destroyBody` mid-contact + swap-remove** | Destroy `boxA` while `boxB` swap-moves to dense index `1` | **PASS:** `End = (floor, boxA)`, `Persist = (floor, boxB)`, `Begin = 0` | **PASS** (identical) |
| **Handle setter BVH coherence** | `setBodyPos(h, (10,0,0))` followed immediately by `raycast` without `step()` | **PASS:** old pos misses, new pos hits `h` | **PASS** (identical) |
| **4-collider overlap narrowphase** | `ckConvex` box + `ckCompound` + `ckTriMesh` + `ckHeightField` | **PASS:** exact hit & miss across all 4 collider kinds | **PASS** (identical) |
| **Steady-state heap allocs** | 200 frames x 64 alternating pairs in `PairEventTracker` with in-place heapsort | **PASS:** `memBefore = 61440 B`, `memAfter = 61440 B`, **`delta = 0 B`** | **PASS:** **`delta = 0 B`** |

---

## 5. Runnable `examples/` Suite & `README.md` Quickstart Plan

Five standalone, zero-external-dependency runnable examples in `examples/` (all using only `import nim_physics` — **zero `w.arena.*` reach-in**), wired to `nimble examples` in `nim_physics.nimble`:

1. **`examples/falling_boxes.nim`** (~55 lines): Drops 5 dynamic boxes onto a static floor using `createStaticBox` / `createBoxBody`; prints `ContactBeginEvent` / `ContactHitEvent` on impact, demonstrates `overlapAabb` and `overlapPoint`, and asserts all 5 boxes settle near `y = 0.5 m` with `|v| < 0.05 m/s`.
2. **`examples/box_stack.nim`** (~60 lines): Builds a 10-box vertical stack with `enableSleeping = true`, steps 300 frames, and asserts stack height retention (`topY > 9.3 m`), sleeping transition (`isBodySleeping`), `activeContacts(w).len >= 10`, zero spurious post-sleep contact events, and a top-down `raycast` hitting the top box.
3. **`examples/ragdoll.nim`** (~95 lines): Drops a 7-link articulated ragdoll (`Articulation[float64]` torso + head + arms + legs with spherical/revolute limits) onto a static floor + step, printing torso height, joint-limit stability, contact counts, and kinetic energy settling.
4. **`examples/fluid_dam_break.nim`** (~75 lines): Runs a 3D XPBD-PBF dam break (`PbfFluidSystem[float64]`) inside an Akinci boundary tank, reporting particle conservation, wave-front `maxX` progression, max speed, and zero NaNs.
5. **`examples/cosserat_rod.nim`** (~65 lines, showcasing Slice 40): Simulates a clamped 3D Lie-theoretic XPBD Cosserat cantilever rod under gravity coupled to a rigid end-mass via `PhysicsWorld[float64].step()`, reporting tip deflection and segment length conservation (`< 1%` stretch).

**`README.md` Refresh Plan:**
- Update stale counts: `41+` test files / `612+` `[OK]`, `38` validated Cartograph widgets (`20` live-imported), `160+` vault notes, Slice 39–41 status.
- Add a concise (~25-line) **Quickstart** demonstrating `nimble install`, `import nim_physics`, `initWorld`, `createStaticBox`, `createBoxBody`, `step`, `bodyPos`, `contactEvents`, and `overlapAabb`, followed by `nimble examples`.

---

## 6. Cartograph Search, Reuse & Extraction Accounting

- **Symlinks:** Verified `.cartograph/departments -> /home/box/.local/share/cartograph/Departments` and `.cartograph/library -> /home/box/.local/share/cartograph/Widget_Library` are intact.
- **Departments Checked:** `.cartograph/departments/` contains only `woodworking` (no physics department).
- **Widget Library Search:** Audited all **37** `*-nim` widgets in `.cartograph/library/universal/` via `widget.json` metadata and source grep:
  - Related existing low-level widgets (9): `universal-aabb3d-nim`, `universal-bench-stats-nim`, `universal-contact-manifold3d-nim`, `universal-dynamic-bvh3d-nim`, `universal-gen-arena-nim`, `universal-heightfield3d-nim`, `universal-radix-sort64-nim`, `universal-static-bvh3d-nim`, `universal-view-factor3d-nim`.
  - **Gap confirmed:** **0 existing widgets** implement a zero-allocation, swap-remove-safe double-buffered sorted-merge `(uint64, uint64)` pair-event diff engine with sleep-aware carry-forward.
- **Planned Slice 41 Extraction:** Extract **`universal-pair-events-nim` v1.0.0** into `cg/universal_pair_events_nim/` (and publish to Cartograph in Slot 3), live-imported directly by `src/nim_physics/dynamics/world.nim` via `cg/universal_pair_events_nim/src/pair_events_lib` with **zero shadow duplication**. Update Gate 4 in `tests/test_slice39_packaging_and_dedup.nim` to **38 total widgets / 19 active `src/` + 1 bench = 20 live-imported**.

---

## 7. Checklist to Freeze in Cycle 162 (Slot 2 Pre-Flight Spec Freeze)

1. Freeze exact `lent` / `openArray` accessor signatures for `contactEvents(w)` and `activeContacts(w)` under Nim 2.4.4 ARC/ORC.
2. Freeze `overlapPoint` semantics on `ckHeightField` (solid terrain column `y <= h(x, z) + tol` vs thin surface) and `ckCompound` (per-child `subShapeIdx` vs first hit).
3. Freeze `approachSpeed` computation for `ContactHitEvent` (pre-solve relative normal velocity `-dot(vB - vA, n)` captured before substep loop vs post-solve impulse).
4. Freeze `universal-pair-events-nim` v1.0.0 exact API, standalone tests, and adversarial sweep cases (empty, 1-pair, 1024-pair, multi-cluster dedup, swap-remove destroy, sleep/wake/destroy-while-asleep, `f32`/`f64`, `step() == stepParallel()`).
5. Freeze exact invariant bounds for all 5 `examples/*.nim` and verify `nimble verify_pkg` external-consumer compile of the new handle API, contact events, and overlap queries.

---

## 8. Primary References

- Catto, E. (2024). *Box2D v3 Documentation — Events (`b2ContactEvents`, `b2SensorEvents`, `b2ContactHitEvent`) & Simulation*. `https://box2d.org/documentation/group__events.html`
- Rouwe, J. (2022–2025). *Jolt Physics Documentation — `ContactListener`, `BodyInterface`, `NarrowPhaseQuery`*. `https://jrouwe.github.io/JoltPhysics/class_contact_listener.html`
- Dimforge (2024). *Rapier3D User Guide — Scene Queries & Contact Events*. `https://rapier.rs/docs/user_guides/rust/scene_queries`
- Todorov, E., Erez, T., & Tassa, Y. (2012). *MuJoCo: A physics engine for model-based control*. IEEE/RSJ IROS.
- Nordby, R. (2018–2024). *BepuPhysics v2 Documentation & `ContactEvents` Demo*. `https://github.com/bepu/bepuphysics2`
