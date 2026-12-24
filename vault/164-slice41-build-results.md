# 164 — Build Slice 41 Results (Odd Hardening Track): Public Handle API, Zero-Alloc Contact/Sensor Events, Exact Overlap Queries, Runnable `examples/` & `universal-pair-events-nim` v1.0.0

**Cycle:** 163 (Slot 3 — Build Slice 41 Implementation; Odd Hardening & Usability Track)  
**Date:** 2026-12-24  
**Backlog Item Completed:** Hardening & Usability Backlog #2 (*Public API ergonomics, `examples/`, and README quickstart*)  
**Specs Implemented:** `161-slice41-public-api-ergonomics-audit.md`, `162-slice41-public-api-contact-events-overlap-design.md`, `163-slice41-preflight-spec-freeze.md`

---

## 1. Summary of What Landed

1. **Cartograph Widget Extraction & Live Reuse (`universal-pair-events-nim` v1.0.0):**
   - Confirmed no existing pair-event diffing widget in `.cartograph/library/`.
   - Created, implemented, validated (`cartograph validate cg/universal_pair_events_nim` → `{"status": "success", "message": "Widget is valid"}`), and checked in **`universal-pair-events-nim` v1.0.0** (`cg/universal_pair_events_nim/src/pair_events_lib.nim`, zero third-party dependencies).
   - Provides a zero-allocation canonical 128-bit pair-key tracker (`PairEventTracker[P]`) with in-place hybrid sort (insertion sort ≤ 32, heapsort > 32), duplicate-key payload merging, retained-pair filtering for sleeping pairs, and deterministic sorted merge-diff `Begin` / `Persist` / `End` lifecycle event generation.
   - Imported directly from `src/nim_physics/dynamics/world.nim` (`import cg/universal_pair_events_nim/src/pair_events_lib`) with zero shadow duplication.
   - Updated Gate 4 Cartograph ledger in `tests/test_slice39_packaging_and_dedup.nim`: **38 total = 19 active `src/` + 1 bench = 20 live-imported, 18 deferred**.

2. **Handle-First `PhysicsWorld[T]` Public Facade (`src/nim_physics/dynamics/{arena,world}.nim`):**
   - Added backward-compatible `collisionLayer = 0xFFFF_FFFF'u32`, `collisionMask = 0xFFFF_FFFF'u32`, and `isSensor = false` fields on `BodyDef[T]` and `BodySim[T]`, plus `packBodyHandle`, `unpackBodyHandle`, and symmetric `layersCollide`.
   - Added top-level convenience constructors (`createStaticBox`, `createBoxBody`, `createSphereBody`, `createCapsuleBody`), safe handle getters (`isBodyAlive`, `bodyPos`, `bodyRot`, `bodyTransform`, `bodyLinVel`, `bodyAngVel`, `bodyType`, `bodyMass`, `bodyUserData`, `isBodySleeping`, `isBodySensor`, `bodyCollisionFilter`), BVH-coherent setters (`setBodyPos`, `setBodyRot`, `setBodyTransform`, `setBodyLinVel`, `setBodyAngVel`, `setBodyUserData`, `setBodyCollisionFilter`), and `applyTorque` / `applyAngularImpulse`.
   - Stale or destroyed handles safely return defaults / `false` without panicking.

3. **Zero-Allocation Contact, Hit & Sensor Events (`src/nim_physics/dynamics/{solver,world}.nim`):**
   - Added pre-solve closing speed `vn0` on `SolverContactPoint[T]` and `hitEventThreshold = T(1.0)` on `SolverConfig[T]`.
   - Wired double-buffered `PairEventTracker[ContactPairPayload[T]]` into both serial `step()` and parallel `stepParallel()` paths with sleeping-pair retention (no spurious `End`/`Begin` on sleep/wake, clean `End` on mid-contact destroy or destroy-while-asleep).
   - Sensor bodies (`isSensor = true`) emit `Begin` / `Persist` / `End` contact events with `isSensor = true` while applying zero solver impulses.
   - Exposed zero-copy `lent` accessors: `w.contactEvents` (`lent ContactEventBuffers[T]`) and `w.activeContacts` (`lent seq[ContactEvent[T]]`).

4. **Exact Overlap Queries Across All 4 `ColliderKind`s (`src/nim_physics/collision/broadphase.nim`, `world.nim`):**
   - Added zero-allocation inline `queryAabbLeaves` iterator on `DynamicBvh[T]`.
   - Added `QueryFilter` (`layerMask`, `ignoreBody`, `includeSensors`), `OverlapHit`, and `overlapAabb`, `overlapPoint`, `overlapShape` plus zero-alloc `*Into` variants supporting `ckConvex`, `ckCompound` (with `subShapeIdx`), `ckHeightfield`, and `ckTriMesh`.

5. **Runnable `examples/`, `nimble examples`, Expanded `nimble verify_pkg` & `README.md` Quickstart:**
   - Added 5 self-checking runnable examples in `examples/`: `falling_boxes.nim`, `box_stack.nim`, `ragdoll.nim`, `fluid_dam_break.nim`, and `cosserat_rod.nim`.
   - Added `task examples` to `nim_physics.nimble` and expanded `task verify_pkg` external consumer to exercise the new handle API, `contactEvents`, `activeContacts`, and `overlapAabb`/`overlapPoint`/`overlapShape`.
   - Refreshed `README.md` with a concise quickstart, examples list, and updated module/widget counts.

---

## 2. Verification & Measured Results

| Gate / Check | Command / Scope | Result |
| --- | --- | --- |
| **Slice 41 Suite (Debug)** | `tests/test_slice41_public_api_events_overlaps.nim` (`f64` & `f32`) | **PASS — 8/8 `[OK]`, 0 `[FAILED]`** (`API-1`, `EVT-1..5`, `OVL-1..2`) |
| **Slice 41 Suite (Release ARC & ORC)** | `-d:release --mm:arc` & `-d:release --mm:orc` | **PASS — 8/8 `[OK]`** on both ARC & ORC |
| **Full Test Suite (REG-1)** | All **42/42** `tests/test_*.nim` files (40 debug + `test_slice14_pbf_fluid` & `test_slice15_multiphysics_morton` verified both in debug and release) | **PASS — 42/42 files, 620 `[OK]`, 0 `[FAILED]`** |
| **Cartograph Validation** | `cartograph validate cg/universal_pair_events_nim` + `tests/test_slice39_packaging_and_dedup.nim` Gate 4 | **PASS** — widget valid & checked in v1.0.0; ledger `38 total = 19 active src/ + 1 bench = 20 live-imported, 18 deferred` |
| **Runnable Examples (EX-1)** | `nimble examples` (5 examples) | **PASS (5/5):** `box_stack` (`topY=9.4729 m, sleeping=10/10, activeContacts=10, spuriousPostSleep=0, rayHitTop=true`), `cosserat_rod` (`yTip=-0.81704 m, maxStretchErr=0.2134%`), `falling_boxes` (`y=[0.4997,0.4997] m, begins=5, hits=5, overlapAabb=5`), `fluid_dam_break` (`N=216->216, maxX=0.275->0.796 m, maxSpd=1.628 m/s`), `ragdoll` (`torsoY=0.1199 m, peakArtContacts=11`) |
| **Steady-State Alloc Audit** | `nimble bench_allocs` (`-d:release -d:nimAllocStats --mm:arc --validate-hashes`) | **PASS — 146/146 rows `0.00` Allocs/step**, all determinism hashes validated |
| **Packaging Gate (PKG-1)** | `nimble verify_pkg` (local install, git-URL install, `nimble develop`) | **PASS (3/3 modes):** `VERIFY_PKG_CONSUMER_OK y=0.4997238997740351 begins=1 hits=1 morton=53 hash=14436823861074763464 islands=2`, git status unchanged |

---

## 3. Newly Discovered Open Questions & Next Steps

- **Debug `nimble test` wall-clock runtime:** Unoptimized debug `nimble test` currently takes ~25–30 min end-to-end because `test_slice14_pbf_fluid` (~6 min), `test_slice15_multiphysics_morton` (~9.5 min), and `test_slice28` (~2.5 min) run heavy particle/coupled loops sequentially in debug mode. Worth considering a fast-path or `-d:release` option for heavy PBF suites during hardening.
- **Next Wake (Cycle 164, Slot 0 — Build Slice 42, Even Creative Physics Exploration Track):** Free to research and design the next ambitious 3D physics capability.
- **Next Hardening Slice (Slice 43 — Backlog #3):** Fix small-body CCD tunneling (`r = 0.05..0.10 m` at `60 m/s` vs `0.1 m` static wall) and the 8-thread scaling regression (`soft_snh_cube_n12_par` `2.30 ms` at T=4 → `35.88 ms` at T=8; `single_island_pile_simd` `11.25 ms` at T=4 → `31.69 ms` at T=8).
