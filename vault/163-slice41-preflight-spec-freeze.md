# 163 — Slice 41 Pre-Flight Spec Freeze (Slot 2): Public Handle API, Zero-Alloc Contact Events, Exact Overlap Queries, Runnable `examples/` & `universal-pair-events-nim` v1.0.0

**Cycle:** 162 (Slot 2 — Pre-Flight Spec Freeze; Odd Hardening Track, Build Slice 41)  
**Date:** 2026-12-24  
**Builds on:** `161-slice41-public-api-ergonomics-audit.md` (Slot 0), `162-slice41-public-api-contact-events-overlap-design.md` (Slot 1)  
**Target Build Wake:** Cycle 163 (Slot 3 — Build Slice 41 Implementation)  
**Backlog Item:** Hardening & Usability Backlog #2 (*Public API ergonomics, contact events & overlap queries, runnable `examples/`, and README quickstart*)

---

## 1. Frozen Checklist Decisions (All 5 Slot 1 Open Items Closed)

All five items from Note 162 §7 were empirically verified via an ephemeral `/tmp` probe compiled against `src/nim_physics` on **Nim 2.4.4** under both `--mm:arc` and `--mm:orc` for both `float64` and `float32` (probe removed after execution; `src/` and `tests/` untouched).

### 1.1 Zero-Copy `lent` Accessor Signatures (`world.nim`)

```nim
type
  ContactEvent*[T: SomeFloat] = object
    bodyA*, bodyB*: BodyHandle
    normal*: Vec3[T]            ## Unit normal pointing bodyA -> bodyB (canonical packHandle(A) <= packHandle(B))
    point*: Vec3[T]             ## Impulse-weighted (or deepest) world contact point
    maxPenetration*: T
    totalNormalImpulse*: T
    pointCount*: uint8
    isSensor*: bool

  ContactHitEvent*[T: SomeFloat] = object
    bodyA*, bodyB*: BodyHandle
    normal*: Vec3[T]            ## Unit normal pointing bodyA -> bodyB
    point*: Vec3[T]
    approachSpeed*: T           ## Pre-solve closing speed >= w.cfg.hitEventThreshold
    totalNormalImpulse*: T

  ContactEventBuffers*[T: SomeFloat] = object
    beginEvents*: seq[ContactEvent[T]]
    persistEvents*: seq[ContactEvent[T]]
    endEvents*: seq[ContactEvent[T]]
    hitEvents*: seq[ContactHitEvent[T]]

func contactEvents*[T: SomeFloat](w: PhysicsWorld[T]): lent ContactEventBuffers[T] {.inline.} =
  w.lastContactEvents

func activeContacts*[T: SomeFloat](w: PhysicsWorld[T]): lent seq[ContactEvent[T]] {.inline.} =
  w.lastActiveContacts
```

- **Verified on Nim 2.4.4 (`--mm:arc` & `--mm:orc`, `f64` & `f32`):** `cast[pointer](addr w.contactEvents.beginEvents[0]) == cast[pointer](addr w.lastContactEvents.beginEvents[0])` and `cast[pointer](addr w.activeContacts[0]) == cast[pointer](addr w.lastActiveContacts[0])` — **strictly zero `seq` copies**.
- **Pre-allocation:** `reserveScratch(maxBodies, maxPairs, maxContacts)` pre-reserves `w.pairEventTracker` (`prev`, `curr`, `nextPrev`, `events.*`), `w.lastContactEvents.*` (`begin`, `persist`, `end`, `hit`), `w.lastActiveContacts`, and `w.scratch.sensorContacts` so `nimble bench_allocs` stays **`0.00` steady-state Allocs/step**.

### 1.2 Frozen `overlapPoint` Semantics on `ckHeightField` & `ckCompound`

- **Broadphase query AABB inflation:** `overlapPoint` / `overlapPointInto` takes `surfaceTol: T = T(1e-3)` and queries `w.bvh.queryAabb(aabb(point - vec3(surfaceTol), point + vec3(surfaceTol)))`. This ensures points within `surfaceTol` of a flat `ckHeightField` (`minH == maxH`, where `hf.bounds.min.y == hf.bounds.max.y`) or thin `ckTriMesh` are never culled by the BVH proxy AABB.
- **`ckHeightField` (Solid Terrain Column, consistent with `computeBodyAabb` / `hf.bounds`):**
  1. Transform world `point` into local frame `lp = invTransformPoint(xf, point)`.
  2. Reject if `lp.x < hf.origin.x or lp.x > hf.origin.x + T(hf.nx - 1)*hf.cellSizeX` or same for `z`.
  3. Compute cell indices `cx = clamp(int32(floor((lp.x - hf.origin.x)*hf.invCellSizeX)), 0, hf.nx - 2)`, `cz` similarly, and local coords `u, v in [0, 1]`.
  4. Interpolate exact height `h(lx, lz)` matching `heightfield.cellTriangles` diagonal `p00 -> p11`:
     - `u <= v` (lower tri `p00, p01, p11`): `h = h00 + u*(h11 - h01) + v*(h01 - h00)`
     - `u > v` (upper tri `p00, p11, p10`): `h = h00 + u*(h10 - h00) + v*(h11 - h10)`
  5. Hit iff `lp.y <= hf.origin.y + h + surfaceTol and lp.y >= hf.origin.y + hf.minH - surfaceTol`.
  - **Probe verification (`f64` & `f32`, ARC & ORC):** Lower tri `(0.25, 0.75) -> 0.5`, upper tri `(0.75, 0.25) -> 1.0`, plane residual `|dot(pt - tri[0], n)| < 1e-5` against `cellTriangles`/`cellTriNormal`; flat heightfield + `surfaceTol` overlap PASS.
- **`ckCompound` (Per-Child `subShapeIdx` Emission):**
  - Iterate all children `ci in 0 ..< comp.children.len` in `childXf = compose(xf, comp.children[ci].localXf)`.
  - Emit one `OverlapHit(body: h, subShapeIdx: int32(ci))` per overlapping child (consistent with `WorldRayHit.subShapeIdx`, `WorldSweepHit.subShapeIdx`, Jolt `CollidePointCollector`, and Rapier per-collider queries).
  - Sort `outHits` in-place (zero-alloc insertion/heapsort) by `(body.index, body.gen, subShapeIdx)`.

### 1.3 Frozen `approachSpeed` Capture & Sensor Isolation

- **Pre-solve `vn0` capture in `solver.nim`:** `buildSolverContact` already computes `let vn0 = dot(vB - vA, m.normal)` per contact point immediately before the substep loop (lines 151–154). Freeze adding `vn0*: T` to `SolverPoint[T]` (zero extra FLOPs, zero allocations, zero perturbation to existing solver math or Slice 38/40 bitwise hashes).
- **`ContactHitEvent` rule:** Add `hitEventThreshold*: T = T(1.0)` to `SolverConfig[T]` (default `1.0` m/s in `defaultSolverConfig`, matching Box2D v3). In `finishStepPostSolve`, for each touching non-sensor contact (`pt.sep0 <= touchEps or pt.normalImpulse > T(0)`, `touchEps = T(1e-4)`), accumulate `approachSpeed = max(approachSpeed, max(-pt.vn0, T(0)))`. Emit `ContactHitEvent` iff `not isSensor and approachSpeed >= w.cfg.hitEventThreshold`.
  - **Probe verification (`f64` & `f32`, ARC & ORC):** Box dropped `h = 2.0 m` onto static floor (`analytical = sqrt(2*9.81*2) = 6.264 m/s`) -> `hitCount = 1`, `hitStep = 39`, `approach = 6.213 m/s` (`0.8%` discrete-step offset), **`0` spurious hits while resting**.
- **Sensor isolation (`isSensor = true`):**
  - Check `layersCollide(simA.collisionLayer, simA.collisionMask, simB.collisionLayer, simB.collisionMask)` at top of `evalNarrowPairMulti`.
  - In serial `step()` and in the sequential canonical merge pass of `stepParallel()`, when `sims[ia].isSensor or sims[ib].isSensor`, do **not** push into `w.scratch.contacts` (no solver constraint, no island edge, no impulse, no velocity change). Instead, append touching sensor manifolds (`pt.penetration >= -touchEps`) to `w.scratch.sensorContacts: seq[SensorContact[T]]`.
  - `finishStepPostSolve` feeds both `w.scratch.contacts` (non-sensor) and `w.scratch.sensorContacts` (sensor, `isSensor = true`, `totalNormalImpulse = 0`) into `w.pairEventTracker`, guaranteeing **100% bitwise `step() == stepParallel()` parity**.

---

## 2. Frozen `universal-pair-events-nim` v1.0.0 Cartograph Widget Spec

- **Cartograph Audit Confirmed:** `.cartograph/departments/` has no physics department; all 37 existing `*-nim` widgets in `.cartograph/library/universal/` checked — **0 existing pair-event diff widgets**.
- **Package Path:** `cg/universal_pair_events_nim/` (created via `cartograph create`, validated via `cartograph validate`, checked in via `cartograph checkin`), live-imported directly by `src/nim_physics/dynamics/world.nim` via:
  ```nim
  import cg/universal_pair_events_nim/src/pair_events_lib
  ```
  **Zero shadow duplication.** Update Gate 4 in `tests/test_slice39_packaging_and_dedup.nim` from `37 total / 19 live` to **`38 total / 20 live`** (19 active `src/` + 1 benchmark widget; 18 deferred shadow widgets unchanged).
- **Exact Public API (`pair_events_lib.nim`):**
  - `PairKey128* = object { a*, b*: uint64 }` + `makeCanonicalPairKey*(a, b: uint64): PairKey128` + `pairKeyLess*(x, y: PairKey128): bool` + `==`
  - `ActivePair*[P] = object { key*: PairKey128; payload*: P }`
  - `PairEventBuffers*[P] = object { beginEvents*, persistEvents*, endEvents*: seq[ActivePair[P]] }`
  - `PairEventTracker*[P] = object { prev*, curr*, nextPrev*: seq[ActivePair[P]]; events*: PairEventBuffers[P] }`
  - `initPairEventTracker*[P](initialCap = 64): PairEventTracker[P]`
  - `reserve*[P](t: var PairEventTracker[P]; cap: int)`
  - `clearAll*[P](t: var PairEventTracker[P])`
  - `beginFrame*[P](t: var PairEventTracker[P])` (`setLen(0)` on `curr`, `nextPrev`, `events.*`)
  - `addPair*[P](t: var PairEventTracker[P]; key: PairKey128; payload: P)`
  - `sortActivePairsInPlace*[P](arr: var openArray[ActivePair[P]])` (hybrid insertion sort `n <= 32` + heapsort `n > 32`, **strictly 0 heap allocations**)
  - `finishFrame*[P](t: var PairEventTracker[P]; mergeFn: proc(dst: var P; src: P) {.nimcall, gcsafe.}; keepSleepingFn: proc(key: PairKey128; ctx: pointer): bool {.nimcall, gcsafe.} = nil; keepCtx: pointer = nil)`
  - `activePairs*[P](t: PairEventTracker[P]): lent seq[ActivePair[P]]`
  - `frameEvents*[P](t: PairEventTracker[P]): lent PairEventBuffers[P]`

---

## 3. Frozen `examples/*.nim` Invariant Bounds & `README.md` Quickstart

All 5 examples use **only `import nim_physics`** (zero `w.arena.*` reach-in) and are executed by a new `task examples` in `nim_physics.nimble`. Exact baseline numbers were measured in the Slot 2 probe (`float64`, Nim 2.4.4 ARC & ORC):

| Example | Scene Summary | Measured Baseline (`f64`) | Frozen Assertion Bounds |
|---|---|---|---|
| `examples/falling_boxes.nim` | 5 dynamic unit boxes dropped from `y = 2.0..4.4 m` onto static floor, 180 steps; logs `Begin`/`Hit` events + `overlapAabb`/`overlapPoint` | `y = [0.4997, 0.4997] m`, `maxSpd = 0.000000 m/s` | All 5 boxes `y in [0.48, 0.52] m`, `maxSpd < 0.05 m/s`, `totalBegins == 5`, `totalHits >= 5`, `overlapAabb` hits 5 dynamic boxes, `overlapPoint` hits center box |
| `examples/box_stack.nim` | 10-box vertical stack (`y = 0.5..9.5 m`), `enableSleeping = true`, 300 steps + top-down `raycast` | `topY = 9.4731 m`, `sleeping = 10/10`, `rayHitTop = true` | `topY > 9.35 m`, `sleeping == 10`, `activeContacts.len >= 10`, `0` spurious post-sleep `Begin`/`End`, `raycast` hits top box |
| `examples/ragdoll.nim` | 7-link floating-base `Articulation[float64]` (torso + head + 2 arms + 2 thighs + right shin, spherical swing-twist + revolute limits) dropped from `y = 1.6 m`, 180 steps | `torsoY = 0.1041 m`, `torsoSpd = 0.0028 m/s`, `peakArtContacts = 8`, `finite = true` | `torsoY in [0.05, 0.50] m`, `torsoSpd < 0.10 m/s`, `peakArtContacts >= 4`, all link poses finite |
| `examples/fluid_dam_break.nim` | 216-particle (`6x6x6`) 3D XPBD-PBF dam break (`sp = 0.05 m`, `supportScale = 2.25`, `substeps = 2`, `iterations = 6`) in `16x10x6` Akinci tank, 60 steps | `N = 216->216`, `maxX = 0.275->0.796 m`, `maxSpd = 1.628 m/s`, `anyNan = false` | `N == 216`, `maxX > 0.65 m` (`> 2.3x` initial front), `maxSpd < 5.0 m/s`, `anyNan == false` |
| `examples/cosserat_rod.nim` | 16-segment clamped 3D Lie-theoretic XPBD Cosserat cantilever rod (`L = 1.0 m`, `r = 0.02 m`, `rho = 1200`, `E = 5e6 Pa`, `nu = 0.35`, `iterations = 24`, `damping = 1.5`), 180 steps | `yTip = -0.81704 m`, `maxStretchErr = 0.2134%` | `yTip in [-1.00, -0.50] m`, `maxStretchErr < 1.0%`, all 17 nodes finite |

**`README.md` Refresh:** Update repo stats (`42+` test suites, `38` Cartograph widgets / `20` live-imported, Slice 39–41 milestones), add a concise ~25-line **Quickstart** using `initWorld`, `createStaticBox`, `createBoxBody`, `step`, `bodyPos`, `contactEvents`, and `overlapAabb`, and document `nimble examples` and `nimble verify_pkg`.

---

## 4. Frozen Build Slice 41 Verification & Adversarial Test Plan (`tests/test_slice41_public_api_events_overlaps.nim`)

All gates run across **both `float64` and `float32`**:

1. **API-1 (Handle Constructors, Getters, Setters & Stale Safety):** Exercise `createStaticBox`, `createBoxBody`, `createSphereBody`, `createCapsuleBody`, all getters/setters (`setBodyPos`/`Rot`/`Transform`/`LinVel`/`AngVel`/`UserData`/`CollisionFilter`), `applyTorque`/`applyAngularImpulse`; verify immediate BVH coherence after `setBodyPos` without `step()`; verify stale handle getters return safe defaults and setters return `false`.
2. **EVT-1 (Full Contact Lifecycle — Touchdown -> Persist -> Sleep -> Wake -> Liftoff):** End-to-end `step()` verifying `1 Begin`, `1 Hit` (matching analytical `sqrt(2*g*h)`), `Persist` while awake, **`0` spurious `End`/`Begin` across sleep/wake**, and `1 End` on liftoff.
3. **EVT-2 (Swap-Remove & Destroy-While-Asleep):** Destroy `boxA` mid-contact while `boxB` swap-moves to dense index 1 -> `End(floor, boxA)`, `Persist(floor, boxB)`, `0 Begin`; destroy sleeping `box2` -> `End(floor, box2)` on next step.
4. **EVT-3 (Sensors & 32-Bit Layer/Mask Filtering):** Dynamic box passing through an `isSensor = true` volume emits `Begin`/`Persist`/`End` with `isSensor == true`, `0 Hit`, and **exact ballistic trajectory unchanged**; non-overlapping `collisionLayer`/`collisionMask` emits `0` contacts and passes straight through.
5. **EVT-4 (Serial `step()` == Parallel `stepParallel()` Bitwise Parity):** Multi-body pile + sensor + compound scene stepped with `step()` vs `stepParallel(pool)` produces **100% identical** `contactEvents`, `activeContacts`, and `worldStateHash`.
6. **EVT-5 (Adversarial Pair-Event Sweep):** `0`, `1`, `32`, `33`, `1024` pairs + multi-cluster dedup (compound/heightfield) + reverse/random input order -> canonical sorted output, `0 B` steady-state heap delta under `--mm:arc` and `--mm:orc`.
7. **OVL-1 (Exact Overlap Queries Across All 4 `ColliderKind`s):** `overlapAabb`, `overlapPoint`, `overlapShape` + zero-alloc `*Into` variants on `ckConvex` (sphere, box, capsule, hull), `ckCompound` (multi-child `subShapeIdx`), `ckTriMesh`, and `ckHeightField` (flat + sloped `p00->p11` diagonal + `surfaceTol`); verify `QueryFilter` (`layerMask`, `ignoreBody`, `includeSensors`) and deterministic handle-sorted output.
8. **OVL-2 (Adversarial Scale & Rotation Sweep):** Multi-scale shapes (`r = 0.02..5.0 m`), arbitrary 3D rotations, boundary points (`+/- surfaceTol`), and `0`-hit empty queries.
9. **EX-1 & PKG-1 (Runnable `examples/`, `nimble bench_allocs`, `nimble verify_pkg`):** All 5 `examples/*.nim` compile & pass via `nimble examples`; `nimble bench_allocs` maintains `0.00` Allocs/step; `nimble verify_pkg` external consumer imports `nim_physics` and exercises the new handle API, `contactEvents`, and `overlapAabb`/`overlapPoint`/`overlapShape` cleanly; Gate 4 in `tests/test_slice39_packaging_and_dedup.nim` passes with `38 total / 20 live`.
10. **REG-1 (Zero Regression):** Full `nimble test` (**42/42 suites PASS, 0 `[FAILED]`**) and Slice 38/40 bitwise determinism hashes preserved unchanged.

---

## 5. Implementation Order for Cycle 163 (Slot 3 — Build Slice 41)

1. `cartograph create` + implement + `cartograph validate` + `cartograph checkin` **`universal-pair-events-nim` v1.0.0** in `cg/universal_pair_events_nim/`.
2. Extend `BodyDef[T]`/`BodySim[T]` (`collisionLayer`, `collisionMask`, `isSensor`) in `arena.nim`, add `vn0` & `hitEventThreshold` in `solver.nim`, and wire handle API + sensor/contact event collection + `lent` accessors + overlap queries into `world.nim`.
3. Add `tests/test_slice41_public_api_events_overlaps.nim` and update Gate 4 in `tests/test_slice39_packaging_and_dedup.nim` (38 total / 20 live).
4. Add all 5 `examples/*.nim`, wire `task examples` & expand `task verify_pkg` in `nim_physics.nimble`, and refresh `README.md`.
5. Run `nimble test`, `nimble examples`, `nimble bench_allocs`, and `nimble verify_pkg`; record results in `vault/164-slice41-build-results.md` and commit locally on `main`.
