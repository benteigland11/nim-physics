# 050 — World-Level Rotational CCD Pipeline, Compound/TriMesh/HeightField Sweeps & Post-TOI Response

**Cycle:** 49 (Slot 1 — Research & Synthesis)  
**Target Build:** Build Slice 13 (Cycle 51)  
**Prototype:** `vault/prototypes/rot_ccd_world_proto.nim` (Nim 2.4.4, `-d:release --mm:arc`, verified for `float32` and `float64`)

---

## 1. Motivation & Audit of Current `world.nim` CCD

Inspection of `finishStepPostSolve` (`src/nim_physics/dynamics/world.nim:965-988`) and `sweepShape` (`world.nim:649-760`) revealed **seven architectural flaws** in the existing linear-cast CCD:
1. **Translation-only:** Ignores `deltaRotVec`. Spinning blades, tumbling rods, and rotating compound arms tunnel straight through obstacles even when `deltaPos == 0`.
2. **Unilateral / static-target assumption:** Passes `zeroVec3[T]()` for target displacement and ignores target rotation; head-on dynamic–dynamic bodies pass through each other or stop at stale start-of-step ghost poses.
3. **Order-dependent sequential clamping:** Iterating `0 ..< nBodies` without chronological TOI sorting makes dynamic–dynamic collisions depend on arena slot order.
4. **Leaves `deltaRotVec` unclamped:** Line 983 scales only `deltaPos` by `max(0, hit.fraction - 1e-3)`, so step 5 commits the full `deltaRotVec` right into the obstacle.
5. **Broken post-TOI velocity response:** Line 984–986 projects only `linVel` along `hit.normal`, ignoring lever-arm angular velocity `omega x r`, rigid-body effective mass, restitution, and partner-body momentum transfer.
6. **Heap allocations in inner loops:**
   - `world.nim:694,723` constructs `convexHullShape([v0, v1, v2], T(0))` (heap `seq[Vec3[T]]`) for every triangle tested.
   - `gjk_epa.nim:663-691` (`gjkClosestShapes`) allocates Nim `{.closure.}` environments on the heap on every GJK call inside Q-APCA (10–56 heap closures per pair).
7. **Compound lever-arm neglect:** Sweeping compound children linearly from `childXfW` ignores the curved arc of `child.localXf.translation` rotating around the parent COM.

---

## 2. Zero-Allocation Generic GJK & Stack-Only `TriShape[T]`

Replacing closure-based `SupportFn[T]` with a direct generic `gjkClosestDirect[T, SA, SB]` (inlining `supportWorld(sA, xfA, dir, origin)` for both `ConvexShape[T]` and a stack-only `TriShape[T] = object; verts: array[3, Vec3[T]]; convexRadius: T`) AND applying the scale-aware `pointOutsidePlaneFixed` coplanar-tetrahedron fix discovered in Cycle 48:
- **Heap allocations:** `memDelta = 0 B` across 500 consecutive bilateral tumbling Q-APCA queries (verified in both `float32` and `float64`).
- **Throughput:** **6.62 µs (`f32`) / 6.79 µs (`f64`)** per bilateral tumbling box–box hit query — **2.18× (`f32`) / 2.35× (`f64`) faster** than Cycle 48's closure-based `rot_ccd_qapca.nim` (14.46 µs / 15.96 µs)!

---

## 3. World-Level Dynamic–Dynamic Bilateral TOI Pipeline

### 3.1 Inscribed-Radius Trigger Threshold (Jolt-style, Tightened)
Define each body's inscribed sphere radius `innerRadius` centered at its COM (`radius` for sphere, `min(hx, hy, hz)` for box, `capsuleRadius` for capsule, minimum child-center-to-surface bound for compound). Trigger rotational CCD on an awake dynamic `ccdEnabled` body `i` iff:
$$\|\Delta x_i\| + r_{\text{axis}, i} \|\Delta \theta_i\| > \alpha_{\text{ccd}} \cdot r_{\text{inner}, i}, \quad \alpha_{\text{ccd}} = 0.5$$
**Geometric guarantee:** Even against a zero-thickness `ckTriMesh` plane, if no point moves more than $0.5 \, r_{\text{inner}}$, the COM can never cross more than $0.5 \, r_{\text{inner}}$ past the plane, so EPA can never flip the normal on a body that skips CCD.

### 3.2 Two-Tier Swept Broadphase (Zero BVH Mutations, Zero Missed Fast-vs-Fast Pairs)
Because persistent `w.bvh` still holds start-of-step fat AABBs during `finishStepPostSolve` (before step 5 updates them):
1. Compute `sweptRotationalAabb` for every triggered `ccdEnabled` body `i` AND for every awake dynamic body `j` whose swept AABB escapes its current `w.bvh.fatBounds(proxyId)` (stored in `scratch.ccdFastDyn`, typically tiny).
2. Query persistent `w.bvh.queryAabb(sweptAabb[i], scratch.ccdBvhOut, scratch.bvhStack)` — catches all static, kinematic, sleeping, and slow dynamic obstacles.
3. Pairwise AABB-test each triggered CCD body `i` against `scratch.ccdFastDyn` — guarantees 100% recall on head-on fast-dynamic vs fast-dynamic collisions without mutating `w.bvh`.
4. Canonicalize pairs to `(min(i,j), max(i,j))`, sort deterministically with `sortBodyPairsRadix`, and deduplicate in-place.

### 3.3 Chronological Bilateral TOI Ordering & Piecewise 2-Pass Re-Sweep
1. **Pass 1:** Evaluate bilateral Q-APCA on every deduplicated candidate pair `(ia, ib)` (with `tMax = T(1)`), collecting `tsHit` events into `scratch.ccdHits`.
2. **Deterministic sort:** Sort `scratch.ccdHits` by `(toi, bodyA, bodyB)`.
3. **Chronological clamp & impulse:** Maintain per-body `bodyToi[i] = T(1)` and `bodyClamped[i] = false`. For each hit `(t, A, B)`:
   - If `t > bodyToi[A]` or `t > bodyToi[B]`, skip (stale: one partner stopped earlier).
   - Clamp `bodyToi[A] = t` (if dynamic) and `bodyToi[B] = t` (if dynamic); mark `bodyClamped`.
   - Apply bilateral rigid-body impact impulse at exact TOI pose `(evalTransform(mA, t), evalTransform(mB, t))`.
4. **Pass 2 (Stale-partner piecewise re-sweep, bounded 1 extra pass):**
   - If body B was clamped at `t_B < 1`, then during `[t_B, 1]` B is stationary at `evalTransform(mB, t_B)`. Any candidate pair `(C, B)` where C was NOT yet clamped (or `bodyToi[C] > t_B`) re-tests C's remaining motion `[t_B, bodyToi[C]]` against stationary B at `t_B`.
   - Empirically verified in **Scenario B** (`rot_ccd_world_proto.nim`): B hits static wall at `t = 0.1250`; Pass 1 C-vs-unclamped-B returns `tsSeparated`; Pass 2 C-vs-stopped-B catches exact hit at `t = 0.5000`!
5. **Determinism:** Both `step()` and `stepParallel()` call the exact same `finishStepPostSolve(dt)`. With deterministic pair sorting and `(toi, bodyA, bodyB)` tie-breaking, serial and parallel runs remain 100% bitwise identical.

---

## 4. Sweeps Against `ckTriMesh`, `ckHeightField`, and `ckCompound` — & The Internal-Edge Seam Trap

### 4.1 Zero-Alloc Dispatch
- **`ckTriMesh`:** Transform world `sweptRotationalAabb` into mesh local space; call stack-only `static_bvh.queryAabbInto(mesh, localSwept, candTris)` (0 allocs); test each triangle via stack-only `TriShape[T]` with dynamically shrinking `tMax = bestToi`.
- **`ckHeightField`:** Call O(1) `heightfield.queryAabbCells(hf, localSwept)` (0 allocs); iterate `(cx, cz, uIdx)` testing `TriShape[T](verts: cellTriangles(...))` with shrinking `tMax = bestToi`.
- **`ckCompound`:** Every child `ci` of a rotating compound body has exact motion `RigidMotion(pos0: posA, rot0: rotA, disp: deltaPosA, dTheta: deltaRotVecA, localXf: cmp.children[ci].localXf)`. For target `ckCompound`, use `queryCompoundAabbInto` (stack-only) when static and child-vs-child swept-AABB culling when moving. Verified in **Scenario E**: rotating T-bar catches offset cross-arm `hitChild = 1` at `toi = 0.70134` vs wall and `toi = 0.07330` across 16 `HeightField` triangles.

### 4.2 Critical Finding: Resting-Contact Sliding Across Internal Triangle Seams
Empirical testing in **Scenario D** uncovered a classic production CCD bug:
- A box resting on a flat tessellated `ckTriMesh` floor with 1 mm solver penetration (`y_bottom = -0.001`) slides horizontally from triangle 1 into coplanar triangle 0.
- Triangle 1 returns `tsOverlapping` at `t = 0` (correctly ignored so resting bodies don't stick).
- **HOWEVER**, triangle 0 is NOT overlapping at `t = 0`, so at `t = 0.25` Q-APCA reports a **`tsHit` against triangle 0's shared internal diagonal edge** with a horizontal normal `(-1, 0, 0)` — which would slam a fast sliding box dead into a flat floor!
- **Exact Fix (Jolt ActiveEdges + Approach-Velocity Filter):**
  1. For every `ckTriMesh` / `ckHeightField` `tsHit`, classify the witness point `pointB` into its triangle Voronoi region `0..6` (`classifyTriRegion`).
  2. Apply `fixupInternalEdgeNormal(faceNormal, activeMask, -r.normal, region)` (already in `static_bvh.nim` / `heightfield.nim`).
  3. Compute relative approach velocity along the **fixed** normal `n_fixed = -fixedUp` (A → B): `vn = dot(vRel_at_hit, n_fixed)`.
  4. If `vn >= -velSlop` (e.g. `-1e-4`), the body is moving parallel to or away from the true surface normal → **discard as an internal-edge ghost hit!**
- **Verified in Scenarios C & D:**
  - Scenario C (spinning rod genuinely falling onto seam): `rawUp = (-0.0043, 1.0000, -0.0043)` → `fixedUp = (0, 1, 0)`, approaching, **caught cleanly at `toi = 0.27348`**.
  - Scenario D (resting box sliding at 120 m/s across flat diagonal seam): **`validHits = 0, ghostRejected = 1`** — slides freely with zero sticking and zero phantom bounce!

---

## 5. Post-TOI Clamping & Bilateral Impact Impulse Conservation

1. **Joint clamping (no arbitrary `-1e-3` backoff needed):**
   ```nim
   state.deltaPos = state.deltaPos * tHit
   state.deltaRotVec = state.deltaRotVec * tHit
   ```
   Because Q-APCA terminates at separation $\le \text{targetDist}$ ($10^{-4}$ m) and `RigidMotion.evalTransform(t)` matches `finishStepPostSolve`'s `quatFromRotationVector(deltaRotVec * t) * rot0` geodesic identically, clamping directly to `tHit` leaves **zero penetration** (`postInter = false, postDist = 8.39e-5 m` in both `f32` and `f64`).
2. **Bilateral impact impulse at TOI pose:** Using world inverse inertia $I^{-1}(t^*)$ at the TOI orientation, lever arms $r_A, r_B$ from TOI COMs, restitution $e = \max(e_A, e_B)$ above `restitutionThreshold`, and optional Coulomb friction $\mu = \sqrt{\mu_A \mu_B}$:

| Precision | Restitution $e$ | TOI ($10$ iters) | Post-Clamp Dist | $\|\Delta P\|$ | $\|\Delta L\|$ | $\Delta KE$ (J) |
|---|---:|---:|---:|---:|---:|---:|
| `float32` | 1.0 | 0.662554 | `8.39e-05 m` (no overlap) | `3.81e-06` | `9.90e-07` | `-4.88e-04` |
| `float32` | 0.5 | 0.662554 | `8.39e-05 m` (no overlap) | `0.00` | `1.12e-06` | `-94.29` (dissipative) |
| `float32` | 0.0 | 0.662554 | `8.39e-05 m` (no overlap) | `0.00` | `7.73e-07` | `-125.73` (dissipative) |
| `float64` | 1.0 | 0.662554 | `8.39e-05 m` (no overlap) | `7.11e-15` | `2.40e-15` | `-9.09e-13` |
| `float64` | 0.5 | 0.662554 | `8.39e-05 m` (no overlap) | `0.00` | `2.36e-15` | `-94.04` (dissipative) |
| `float64` | 0.0 | 0.662554 | `8.39e-05 m` (no overlap) | `0.00` | `6.28e-16` | `-125.39` (dissipative) |

---

## 6. Zero-Allocation `WorldScratch` Layout for Slice 13

Add to `WorldScratch[T]` (pre-reserved in `reserveScratch`):
- `ccdTriggered*: seq[int32]` (cap `bCap`)
- `ccdFastDyn*: seq[int32]` (cap `bCap`)
- `ccdSweptAabbs*: seq[Aabb[T]]` (cap `bCap`)
- `ccdBodyToi*: seq[T]` (cap `bCap`)
- `ccdBodyClamped*: seq[uint8]` (cap `bCap`)
- `ccdBvhIds*: seq[int32]` (cap `bCap`)
- `ccdPairs*: seq[BodyPair]` (cap `pCap`)
- `ccdHits*: seq[CcdHit[T]]` (cap `pCap`)
- Static-mesh / compound child queries use stack-allocated `array[64, int32]` with `queryAabbInto` / `queryCompoundAabbInto` (with fallback only if overflow).

---

## 7. Cartograph Registry Audit & Extraction Plan

- **Departments checked:** `.cartograph/departments/` has only `woodworking` (no physics department).
- **Library searched:** `rg -L -i "ccd|sweep|toi|conservative|cast|bvh|manifold|gjk|epa|compound|heightfield|trimesh" .cartograph/library --glob "widget.json"`.
- **Reused Nim widgets:** `universal-quat3d-nim`, `universal-aabb3d-nim`, `universal-dynamic-bvh3d-nim`, `universal-static-bvh3d-nim` (`queryAabbInto`, `fixupInternalEdgeNormal`), `universal-heightfield3d-nim` (`queryAabbCells`, `cellTriangles`, `activeEdgeMaskAt`), and `universal-gjk-epa3d-nim` (will sync the scale-aware `pointOutsidePlane` coplanar-tet fix).
- **Extraction for Build Slice 13:** `universal-rotational-ccd3d-nim` v1.0.0 — self-contained zero-alloc generic `gjkClosestDirect`, `TriShape[T]`, `RigidMotion[T]`, `computeAxisBounds`, `sweptRotationalAabb`, and `toiQApca` (no closures, 0 B heap allocs, ~6.6–6.8 µs bilateral query).

---

## 8. References
- Mirtich, B. (1996). *Impulse-based Dynamic Simulation of Rigid Body Systems* (Conservative Advancement & chronological TOI).
- Rouwe, J. (2022–2025). *Jolt Physics*: `MotionQuality::LinearCast`, `ResolveCCDContacts`, `ActiveEdges` internal-edge normal voiding, and `0.75 * innerRadius` CCD motion threshold.
- Catto, E. (2013–2024). *Box2D / Box2D v3*: `SolveTOI`, resting-contact exclusion, and deterministic bilateral TOI clamping.
- Coumans, E. (2015). *Bullet Physics*: `btContinuousConvexCollision` and `btGjkEpaPenetrationDepthSolver`.
