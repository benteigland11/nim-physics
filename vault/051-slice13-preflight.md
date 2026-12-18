# 051 — Build Slice 13 Pre-Flight Spec: Rotational Swept CCD (Q-APCA), Scale-Aware GJK Tetrahedron Fix & World Bilateral TOI Pipeline

**Date:** 2026-12-18  
**Cycle:** 50 (Slot 2 — Build Slice 13 Pre-Flight Spec)  
**Builds on:** Notes `049-rotational-swept-ccd-and-conservative-advancement.md` & `050-world-rotational-ccd-pipeline-and-post-toi-response.md`  
**Target build wake:** Cycle 51 (Slot 3 — Build Slice 13)

---

## 1. Scope of Build Slice 13

Implement full 3D rotational swept Continuous Collision Detection (Quadratic Axial-Projection Conservative Advancement, Q-APCA), fix the Cycle 48 coplanar-tetrahedron GJK degeneracy across both `src/` and Cartograph `cg/`, and upgrade `PhysicsWorld` from linear-only single-body CCD to a zero-allocation, deterministic, bilateral dynamic–dynamic & terrain rotational TOI pipeline across generic `T: SomeFloat` (`float32` and `float64`):

1. **`src/nim_physics/collision/gjk_epa.nim` & `cg/universal_gjk_epa3d_nim/src/universal_gjk_epa3d_nim.nim`**: Fix the coplanar-tetrahedron signed-volume degeneracy in `pointOutsidePlane` + `closestOnTetrahedron`; validate and check in `universal-gjk-epa3d-nim` v1.1.1.
2. **`src/nim_physics/collision/tri_narrowphase.nim`**: Export `classifyPointOnTriangle*` so CCD terrain seam filtering reuses the exact same Voronoi region classifier feeding `fixupInternalEdgeNormal`.
3. **`src/nim_physics/collision/rotational_ccd.nim`** (new module, backed by / extracted as Cartograph `universal-rotational-ccd3d-nim` v1.0.0):
   - Stack-only `TriShape[T]` + inline `supportLocal` / `supportWorld`.
   - Zero-allocation generic `gjkClosestDirect[T, SA, SB]` with scale-aware `pointOutsidePlane`.
   - `RigidMotion[T]`, `ToiStatus`, `ToiResult[T]`, `evalTransform`, `innerRadius`, `computeAxisRadius`, `computeAxisBounds`, `sweptRotationalAabb` (cylinder $\cap$ chord-sagitta), and `toiQApca[T, SA, SB]`.
4. **`src/nim_physics/dynamics/world.nim`**:
   - Upgrade `finishStepPostSolve` step 4 to the full two-tier bilateral rotational CCD pipeline: $0.5\,r_{\text{inner}}$ trigger threshold, zero-mutation persistent BVH + `ccdFastDyn` broadphase, radix-sorted canonical pairs, `ckConvex` / `ckCompound` / `ckTriMesh` / `ckHeightField` rotational TOI dispatch, Jolt ActiveEdges + approach-velocity terrain seam ghost-hit filter, chronological `(toi, bodyA, bodyB, subA, subB)` joint clamping of `deltaPos` & `deltaRotVec`, piecewise 2-pass stale-partner re-sweep, sleeping-body wake-up, and TOI-pose bilateral impact impulses.
   - Add `world.sweepShapeRotational` and eliminate the per-triangle heap `seq` allocation (`convexHullShape([tri[0], ...])`) in `world.sweepShape` on `ckTriMesh` / `ckHeightField`.
   - Pre-reserve all `ccd*` buffers in `WorldScratch` / `reserveScratch` for `0.00 allocs/step`.
5. **`src/nim_physics.nim`**: Import and export `rotational_ccd`.
6. **`tests/test_slice13_rotational_ccd.nim`**: Full `RCCD-1 .. RCCD-10` unit & numerical invariant suite across `float32` and `float64`.
7. **`benchmarks/bench_suite.nim`**: Add `rotational_ccd_blades` (fast-spinning thin blades & tumbling boxes colliding with static `ckTriMesh` + dynamic targets) verifying `0.00 allocs/step` and exact `T = 1..8` bitwise hashes.
8. **Cartograph extraction & maintenance**: Create, validate, and check in `universal-rotational-ccd3d-nim` v1.0.0; validate and check in `universal-gjk-epa3d-nim` v1.1.1.

---

## 2. Live Codebase Integration Audit — 10 Traps Caught Before Coding

Audited live `gjk_epa.nim`, `cg/universal_gjk_epa3d_nim`, `shapes.nim`, `broadphase.nim`, `static_bvh.nim`, `heightfield.nim`, `compound.nim`, `tri_narrowphase.nim`, `queries.nim`, `arena.nim`, `solver.nim`, `world.nim`, `tests/test_dynamics.nim`, and `benchmarks/bench_suite.nim`:

1. **Trap 1 — Dual `pointOutsidePlane` coplanar-tetrahedron bug (`src/` AND `cg/`):**
   Both `src/nim_physics/collision/gjk_epa.nim:186` and `cg/universal_gjk_epa3d_nim/src/universal_gjk_epa3d_nim.nim:204` independently compare signed volume `abs(signD)` to `eps^2`.
   **Fix:** Apply the scale-aware test `signD * signD <= dot(n, n) * max(T(1), max(lengthSq(opp - a), lengthSq(-a))) * (eps[T]() * eps[T]() * T(16))` in **both** files, require all 4 faces non-degenerate AND `side < 0` before returning `inside = true`, and check in `universal-gjk-epa3d-nim` v1.1.1.

2. **Trap 2 — `classifyPointOnTriangle` is private in `tri_narrowphase.nim:83`:**
   `func classifyPointOnTriangle[T: SomeFloat](p, a, b, c: Vec3[T]): int` has no `*` export.
   **Fix:** Export `classifyPointOnTriangle*` in `src/nim_physics/collision/tri_narrowphase.nim` so `world.nim`'s CCD terrain seam filter shares the exact Voronoi region classifier (`0=face, 1=ab, 2=bc, 3=ca, 4=v0, 5=v1, 6=v2`) used by `fixupInternalEdgeNormal`.

3. **Trap 3 — Stack buffer sizing & `queryAabb` conventions across 3 BVH types:**
   - `DynamicBvh.queryAabb(tree, bounds, outIds, scratchStack)` (`broadphase.nim:355`) clears `outIds` and `scratchStack` internally and returns dense body indices (`userId: int32`), NOT `ProxyId`.
   - `StaticTriMesh.queryAabbInto(mesh, localQuery, outTris)` (`static_bvh.nim:420`) caps at `outTris.len`. A fast swept AABB across a dense mesh can easily exceed 64 triangles.
   - `CompoundShape.queryCompoundAabbInto` (`compound.nim:298`) uses `MaxCandidateChildren = 128`.
   **Fix:** Use stack `array[256, int32]` (1 KB) for `StaticTriMesh` CCD queries and `array[MaxCandidateChildren, int32]` for `CompoundShape`, zero heap allocs.

4. **Trap 4 — `collideConnected == false` joint pairs must be excluded from CCD:**
   `world.nim:855` suppresses narrowphase contacts for active joints with `collideConnected == false`. Without the same check in CCD, fast-spinning jointed limbs (`ccdEnabled = true`) would self-clamp against their parent body.
   **Fix:** Extract `isPairBlockedByJoint[T](w: ptr PhysicsWorld[T]; ia, ib: int32): bool` and call it in both `evalNarrowPairMulti` and the CCD pair filter.

5. **Trap 5 — Sleeping dynamic bodies struck by a fast CCD body must wake immediately:**
   In `finishStepPostSolve`, sleeping dynamic bodies are skipped in step 5 and stay `bsSleeping` unless explicitly woken. Applying a TOI impulse to a sleeping target without waking it would freeze its nonzero velocity until an island wakes it.
   **Fix:** On any accepted TOI hit where dynamic body `j` is sleeping, call `w.wakeBody(w.arena.sims[j].handle)` before applying the bilateral TOI impact impulse.

6. **Trap 6 — `invInertiaWorld` in `BodySim` is at start-of-step `rot0`, not TOI `rot(t*)`:**
   Step 4 of `finishStepPostSolve` runs before step 5 updates `rot` and `invInertiaWorld`. Using `rot0`'s inertia tensor for a body that spun $60^\circ$–$180^\circ$ before $t^*$ breaks angular-momentum and kinetic-energy conservation.
   **Fix:** Compute exact TOI world inverse inertia `inertiaWorldInv(sim.invInertiaBody, qAtT)` at `qAtT = normalize(quatFromRotationVector(dTheta * tHit) * sim.rot)` inside `applyToiImpactImpulse`.

7. **Trap 7 — Per-triangle heap allocation in `world.sweepShape` (`world.nim:709`):**
   `world.sweepShape` currently builds `convexHullShape([tri[0], tri[1], tri[2]], T(0))` (allocating a `seq` per triangle) on `ckTriMesh` and `ckHeightField`.
   **Fix:** Preserve `world.sweepShape`'s exact signature and behavior for full backward compatibility, replace its per-triangle `convexHullShape` with zero-alloc `TriShape[T]` + `toiQApca` (with `dTheta = 0`), and add `world.sweepShapeRotational` for full rotational queries.

8. **Trap 8 — Conservative `innerRadius` for `skConvexHull` and `ckCompound`:**
   `shapes.nim` has no `innerRadius` proc yet.
   **Fix:** Define `innerRadius(s: ConvexShape[T]): T`:
   - `skSphere`: `s.radius`
   - `skBox`: `min(s.halfExtents.x, min(s.halfExtents.y, s.halfExtents.z))`
   - `skCapsule`: `s.capsuleRadius`
   - `skConvexHull`: `max(s.convexRadius, min(ext.x, min(ext.y, ext.z)) * T(0.25))` from local AABB extent (strictly positive & conservative lower bound).
   - `ckCompound`: `min` over all children of `innerRadius(child.shape)` so thin blades/spokes never under-trigger CCD.

9. **Trap 9 — Already-overlapping ($t = 0$) resting contacts vs `DYN-9` compatibility:**
   If a `ccdEnabled` body rests on a floor or in a stack, `toiQApca` returns `tsOverlapping` (`toi = 0`). Clamping `deltaPos *= 0` on `tsOverlapping` would freeze resting bodies!
   **Fix:** Follow Box2D v3 / Jolt: CCD only clamps `tsHit` with `res.toi > T(0)` (newly encountered impacts during $(0, 1]$), because `TGS_Soft` already received and solved any $t = 0$ overlapping contact manifold in step 2–3. Verified against `tests/test_dynamics.nim` `DYN-9`: sphere starts separated at $x = 0$ vs wall surface $x = 0.95$, `defaultBodyDef` has `restitution = 0`, so Q-APCA returns `tsHit` at $t^* \approx 0.6999$, clamps cleanly to $x \approx 0.6999$, kills `vn` to `0`, and satisfies `abs(finalX - 0.70) < 0.01` with $100\times$ margin.

10. **Trap 10 — Bitwise `step == stepParallel(T=1..8)` parity & zero overhead when no CCD bodies exist:**
    Both `step` (`world.nim:2065`) and `stepParallel` (`world.nim:2650`) call `w.finishStepPostSolve(dt)` serially.
    **Fix:** Start `runRotationalCcd` with a fast $O(N)$ check for any awake dynamic `ccdEnabled` body; return immediately if none exist (**0 ns overhead** on non-CCD benchmarks). When active, canonicalize pairs `(min, max)`, sort via `sortBodyPairsRadix(w.scratch.ccdPairs, w.scratch.pairRadixBuf)`, deduplicate, and sort `ccdHits` canonically by `(toi, bodyA, bodyB, subA, subB)` — guaranteeing 100% bitwise parity between `step` and `stepParallel(T=1..8)`.

---

## 3. Frozen Public API Specification

### 3.1 `src/nim_physics/collision/rotational_ccd.nim`
```nim
type
  TriShape*[T: SomeFloat] = object
    verts*: array[3, Vec3[T]]
    convexRadius*: T

  RigidMotion*[T: SomeFloat] = object
    pos0*: Vec3[T]
    rot0*: Quat[T]
    disp*: Vec3[T]
    dTheta*: Vec3[T]
    localXf*: Transform[T]

  ToiStatus* = enum
    tsSeparated
    tsHit
    tsOverlapping
    tsMaxIter

  ToiResult*[T: SomeFloat] = object
    status*: ToiStatus
    toi*: T
    normal*: Vec3[T] ## Unit normal pointing A -> B at TOI
    pointA*, pointB*: Vec3[T]
    iterations*: int

func triShape*[T: SomeFloat](v0, v1, v2: Vec3[T]; convexRadius: T = T(0)): TriShape[T] {.inline.}
func supportLocal*[T: SomeFloat](tri: TriShape[T]; dir: Vec3[T]): Vec3[T] {.inline.}
func supportWorld*[T: SomeFloat](tri: TriShape[T]; xf: Transform[T]; dir: Vec3[T]; origin: Vec3[T] = zeroVec3[T]()): Vec3[T] {.inline.}

func innerRadius*[T: SomeFloat](s: ConvexShape[T]): T {.inline.}
func evalTransform*[T: SomeFloat](m: RigidMotion[T]; t: T): Transform[T] {.inline.}
func computeAxisRadius*[T: SomeFloat](s: ConvexShape[T]; localXf: Transform[T]; rot0: Quat[T]; omegaDirWorld: Vec3[T]): T
func computeAxisRadius*[T: SomeFloat](tri: TriShape[T]; localXf: Transform[T]; rot0: Quat[T]; omegaDirWorld: Vec3[T]): T {.inline.}
func computeAxisBounds*[T: SomeFloat](s: ConvexShape[T]; localXf: Transform[T]; rot0: Quat[T]; omegaDirWorld: Vec3[T]): tuple[zMin, zMax, rAxis: T]
func sweptRotationalAabb*[T: SomeFloat](s: ConvexShape[T]; m: RigidMotion[T]): Aabb[T]

proc gjkClosestDirect*[T: SomeFloat; SA, SB](
  sA: SA; xfA: Transform[T];
  sB: SB; xfB: Transform[T];
  initialDir: Vec3[T] = zeroVec3[T]();
  relTol: T = T(0);
  absTol: T = T(0);
  maxIter: int = 64;
): GjkResult[T]

proc toiQApca*[T: SomeFloat; SA, SB](
  sA: SA; mA: RigidMotion[T];
  sB: SB; mB: RigidMotion[T];
  tMax: T = T(1);
  targetDist: T = T(1e-4);
  maxIter: int = 64;
): ToiResult[T]
```

### 3.2 `src/nim_physics/dynamics/world.nim` Additions
- New scratch fields in `WorldScratch[T]` (pre-reserved in `reserveScratch`):
  ```nim
  CcdHit*[T: SomeFloat] = object
    toi*: T
    bodyA*, bodyB*: int32
    subA*, subB*: int32
    normal*: Vec3[T]   ## Unit normal pointing A -> B
    pointA*, pointB*: Vec3[T]
  ```
  - `ccdTriggered*: seq[int32]` (cap `bCap`)
  - `ccdFastDyn*: seq[int32]` (cap `bCap`)
  - `ccdSweptAabbs*: seq[Aabb[T]]` (cap `bCap`)
  - `ccdBodyToi*: seq[T]` (cap `bCap`)
  - `ccdBodyClamped*: seq[uint8]` (cap `bCap`)
  - `ccdBvhIds*: seq[int32]` (cap `bCap`)
  - `ccdPairs*: seq[BodyPair]` (cap `pCap`)
  - `ccdHits*: seq[CcdHit[T]]` (cap `pCap`)
- New world spatial query:
  ```nim
  proc sweepShapeRotational*[T: SomeFloat](
    w: PhysicsWorld[T];
    shape: ConvexShape[T];
    motion: RigidMotion[T];
    maxFraction: T = T(1);
    ignoreBody: BodyHandle = InvalidBodyHandle;
  ): WorldSweepHit[T]
  ```
- Upgraded `finishStepPostSolve` step 4:
  1. Trigger check: `length(deltaPos) + rAxis * length(deltaRotVec) > T(0.5) * innerR` for awake dynamic `ccdEnabled` bodies.
  2. Two-tier swept broadphase: persistent `w.bvh.queryAabb` + `ccdFastDyn` pairwise test; filter self, both-non-dynamic, and `isPairBlockedByJoint`; canonicalize `(min, max)`, radix-sort, deduplicate.
  3. Pairwise rotational TOI dispatch across all combinations of `ckConvex`, `ckCompound`, `ckTriMesh`, and `ckHeightField`. For `ckTriMesh` / `ckHeightField` hits, run `classifyPointOnTriangle` + `fixupInternalEdgeNormal` + approach-velocity filter (`dot(vRel, fixedNormal) < -T(1e-4)`) to eliminate flat-seam ghost hits.
  4. Chronological sort of `ccdHits` by `(toi, bodyA, bodyB, subA, subB)`; clamp `deltaPos` & `deltaRotVec` for first-hit bodies; wake sleeping dynamic partner; apply exact TOI-pose bilateral impact impulse (with restitution above `w.cfg.restitutionThreshold` and Coulomb friction `sqrt(muA * muB)`); perform 1 piecewise re-sweep pass for stale pairs whose partner was clamped earlier.

---

## 4. Numerical Invariant & Verification Plan (`RCCD-1 .. RCCD-10`)

All tests in `tests/test_slice13_rotational_ccd.nim` must pass in **both `float32` and `float64`** under Debug, Release ARC (`-d:release --mm:arc`), and Release ORC (`-d:release --mm:orc`), alongside the entire existing `nimble test` suite:

| Gate | Description | Pass Criterion |
|---|---|---|
| **RCCD-1** | Scale-aware GJK coplanar-tet regression | 0 false positives across 20,000 random tumbling separated pairs in `f32` & `f64` (including the exact Cycle 48 12.86 cm reproducer) |
| **RCCD-2** | `sweptRotationalAabb` exact containment | 0/1,000 violations across random motions ($\|\Delta\theta\| \in [0, 3\pi]$) for sphere, box, capsule, convex hull; strictly tighter volume than bounding sphere |
| **RCCD-3** | `toiQApca` accuracy & grazing non-stall | Matches dense $N=10,000$ ground-truth TOI within $\le 2\times 10^{-3}$ across long-axis spin, in-plane spin, and tumbling box–box; grazing miss returns `tsSeparated` in $< 40$ iters (no Zeno timeout) |
| **RCCD-4** | Fast-spinning thin blade vs thin static wall | Blade ($2.0 \times 0.04 \times 0.04$ m) spinning at $\omega = 40$ rad/s + $30$ m/s vs $0.04$ m wall: 0 tunneling, zero post-clamp overlap |
| **RCCD-5** | Fast-spinning box vs `ckTriMesh` & `ckHeightField` | 0 tunneling through zero-thickness triangle mesh and heightfield terrain |
| **RCCD-6** | Resting-contact flat `ckTriMesh` / `ckHeightField` seam test | Box resting on flat tessellated 2-triangle floor sliding at $120$ m/s across internal diagonal seam: 0 ghost bounces, 0 sticking, $|\Delta v_x| / v_x < 10^{-3}$ (with $\mu = 0$) |
| **RCCD-7** | Fast dynamic–dynamic bilateral head-on & compound–compound CCD | Two $60$ m/s spinning boxes (and two L-bracket compounds) flying head-on: 0 tunneling, both clamp to same TOI $t^*$ with zero post-clamp overlap |
| **RCCD-8** | Bilateral TOI impact conservation (at TOI pose) | Elastic ($e=1$) oblique tumbling dynamic–dynamic impact: $|\Delta P| < 10^{-4}$ (`f32`) / $10^{-12}$ (`f64`), $|\Delta L| < 10^{-4}$ (`f32`) / $10^{-12}$ (`f64`), $|\Delta KE| / KE < 10^{-3}$ (`f32`) / $10^{-11}$ (`f64`)); inelastic ($e=0.5, 0.0$) strictly dissipative ($\Delta KE < 0$) |
| **RCCD-9** | Sleeping target wake-up & `collideConnected == false` joint exclusion | Fast CCD projectile wakes & transfers momentum to a sleeping dynamic body; fast-spinning welded/hinged limb with `collideConnected = false` does not self-clamp |
| **RCCD-10** | Determinism & zero steady-state allocations | `step` == `stepParallel(T=1,2,4,8)` exact 64-bit `worldStateHash`; `0.00 allocs/step` on `rotational_ccd_blades` under `-d:release -d:nimAllocStats --mm:arc` |

---

## 5. Cartograph Registry Audit & Extraction Plan

- **Departments checked:** `.cartograph/departments/` contains only `woodworking` (no physics department).
- **Library searched:** `rg -L -il "ccd|toi|conservative|rotational|sweep" .cartograph/library --glob "widget.json"` confirmed no rigid rotational CA/TOI widget exists (`universal-thin-shell-ccd-nim` is cloth VF/EE Tight Inclusion only).
- **Reused Nim widgets:** `universal-quat3d-nim`, `universal-aabb3d-nim`, `universal-dynamic-bvh3d-nim`, `universal-static-bvh3d-nim` (`queryAabbInto`, `fixupInternalEdgeNormal`), `universal-heightfield3d-nim` (`queryAabbCells`, `cellTriangles`, `activeEdgeMaskAt`), `universal-radix-sort64-nim`.
- **Updated Nim widget:** `universal-gjk-epa3d-nim` -> **v1.1.1** (sync scale-aware `pointOutsidePlane` coplanar-tetrahedron fix + regression test, `cartograph validate` + `cartograph checkin`).
- **New Nim widget to extract:** `universal-rotational-ccd3d-nim` **v1.0.0** — self-contained zero-alloc generic `TriShape[T]`, `gjkClosestDirect[T, SA, SB]`, `RigidMotion[T]`, `computeAxisRadius`, `computeAxisBounds`, `sweptRotationalAabb`, and `toiQApca[T, SA, SB]` with unit/invariant tests and offline example (`cartograph create` -> `cartograph validate` -> `cartograph checkin`).
