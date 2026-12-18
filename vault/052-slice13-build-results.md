# 052 — Build Slice 13 Results: Rotational Swept CCD (Q-APCA), Scale-Aware GJK Tetrahedron Fix & World Bilateral TOI Pipeline

**Date:** 2026-12-18  
**Cycle:** 51 (Slot 3 — Build Slice 13)  
**Builds on:** `049-rotational-swept-ccd-and-conservative-advancement.md`, `050-world-rotational-ccd-pipeline-and-post-toi-response.md`, `051-slice13-preflight.md`  
**Toolchain:** Nim 2.4.4, Debug / `-d:release --mm:arc` / `-d:release --mm:orc`

---

## 1. Summary of What Was Built

1. **Dual Scale-Aware GJK Coplanar-Tetrahedron Fix (Trap 1):**
   - Fixed `pointOutsidePlane` + `closestOnTetrahedron` in BOTH `src/nim_physics/collision/gjk_epa.nim` and `cg/universal_gjk_epa3d_nim/src/gjk_epa3d_lib.nim` using scale-aware tolerance `signD^2 <= dot(n, n) * max(1, max(|opp - a|^2, |-a|^2)) * (16 * eps^2)` and `bestSq = T(Inf)`.
   - Added coplanar-tetrahedron regression test to `cg/universal_gjk_epa3d_nim/tests/test_gjk_epa3d.nim`, bumped version to **v1.1.1**, validated with `cartograph validate`, and checked in via `cartograph checkin --bump patch`.
2. **Exported `classifyPointOnTriangle*` (Trap 2):**
   - Exported `classifyPointOnTriangle*` in `src/nim_physics/collision/tri_narrowphase.nim` so terrain CCD seam filtering shares the exact Voronoi classifier used by `fixupInternalEdgeNormal`.
3. **New Module `src/nim_physics/collision/rotational_ccd.nim` (exported from `src/nim_physics.nim`):**
   - Generic `T: SomeFloat` (`float32` and `float64`), zero-allocation hot paths: `TriShape[T]`, `RigidMotion[T]`, `ToiStatus`, `ToiResult[T]`, `triShape`, `supportLocal`, `supportWorld`, `innerRadius`, `evalTransform`, `computeAxisRadius`, `computeAxisBounds`, `sweptRotationalAabb` (cylinder $\cap$ chord-sagitta), `gjkClosestDirect[T, SA, SB]`, and `toiQApca[T, SA, SB]` taking `dt = max(dtApca, dtQuad)`.
4. **World Bilateral Rotational CCD Pipeline (`src/nim_physics/dynamics/world.nim`):**
   - Added `CcdHit[T]` and 8 pre-reserved `ccd*` buffers in `WorldScratch[T]` / `reserveScratch` (`0.00 allocs/step`).
   - Fast $O(N)$ early-out when no awake dynamic `ccdEnabled` body exists.
   - Extracted `isPairBlockedByJoint` and shared it between `evalNarrowPairMulti` and `runRotationalCcd` (Trap 4).
   - Two-tier swept broadphase (persistent `DynamicBvh` + `ccdFastDyn`), stack-allocated `array[256, int32]` for `StaticTriMesh` and `array[MaxCandidateChildren, int32]` for `CompoundShape`, radix-sorted canonical pairs, full `ckConvex` / `ckCompound` / `ckTriMesh` / `ckHeightField` rotational TOI dispatch, and Jolt ActiveEdges + approach-velocity terrain seam ghost-hit filter.
   - Zero-allocation in-place chronological sort by `(toi, bodyA, bodyB, subA, subB)`, joint clamping of `deltaPos` & `deltaRotVec` on `tsHit` with `toi > 0` (preserving resting contacts & `DYN-9`), sleeping-partner wake-up (Trap 5), exact TOI-pose `invInertiaWorld` bilateral impact impulse with restitution + Coulomb friction (Trap 6), and Pass-2 piecewise stale-partner re-sweep supporting both unclamped and earlier-tightened (`hit.toi < ccdBodyToi[idx]`) chains.
   - Added `world.sweepShapeRotational` and replaced per-triangle `convexHullShape` heap allocations in `world.sweepShape` with stack-only `TriShape[T]` + `toiQApca` (Trap 7).
5. **Verification & Benchmarks:**
   - Added `tests/test_slice13_rotational_ccd.nim` (`RCCD-1 .. RCCD-10` across `float32` and `float64`).
   - Added `rotational_ccd_blades` benchmark to `benchmarks/bench_suite.nim`.
6. **Cartograph Extraction:**
   - Extracted, validated, and checked in self-contained `universal-rotational-ccd3d-nim` **v1.0.0** in `cg/universal_rotational_ccd3d_nim/`.

---

## 2. Verification Results (`RCCD-1 .. RCCD-10` & Full `nimble test`)

All **14/14** test suites in `nimble test` pass with 0 failures. `tests/test_slice13_rotational_ccd.nim` passed 100% across **Debug**, **Release ARC (`-d:release --mm:arc`)**, and **Release ORC (`-d:release --mm:orc`)** in both `float32` and `float64`:

| Gate | `float32` Measured Result | `float64` Measured Result | Status |
|---|---|---|---|
| **RCCD-1** | `falseDirect=0/20000`, `falseShapes=0/4000` | `falseDirect=0/20000`, `falseShapes=0/4000` | PASS |
| **RCCD-2** | `violations=0/1000`, `avgVolRatioVsSphere=0.604` | `violations=0/1000`, `avgVolRatioVsSphere=0.604` | PASS |
| **RCCD-3** | `longErr=2.49e-05`, `tumbleErr=7.06e-05`, `graze=tsSeparated(5 iters)` | `longErr=2.50e-05`, `tumbleErr=7.07e-05`, `graze=tsSeparated(5 iters)` | PASS |
| **RCCD-4** | `blade post-5-step pos.x=0.4800 (< 1.48)`, 0 overlap, `sweepShapeRotational` hit | `blade post-5-step pos.x=0.4800 (< 1.48)`, 0 overlap, `sweepShapeRotational` hit | PASS |
| **RCCD-5** | 0 tunneling vs zero-thickness `ckTriMesh` & `ckHeightField` | 0 tunneling vs zero-thickness `ckTriMesh` & `ckHeightField` | PASS |
| **RCCD-6** | TriMesh `vx=120.0000 vy=-0.0000`; HF `vx=120.0000 vy=0.0001` | TriMesh `vx=120.0000 vy=0.0000`; HF `vx=120.0000 vy=0.0001` | PASS |
| **RCCD-7** | Head-on spinning boxes & L-compounds 0 tunneling; Pass-2 chain `xC=0.6999 < xB=0.8999 < 1.00` | Head-on spinning boxes & L-compounds 0 tunneling; Pass-2 chain `xC=0.6999 < xB=0.9000 < 1.00` | PASS |
| **RCCD-8** | `e=1.0`: `|dP|=1.97e-06`, `|dL|=2.09e-06`, `dKE=-4.88e-04`; `e=0.5,0.0`: `dKE<0` | `e=1.0`: `|dP|=7.11e-15`, `|dL|=5.44e-15`, `dKE=-4.55e-13`; `e=0.5,0.0`: `dKE<0` | PASS |
| **RCCD-9** | Sleeping target woken & accelerated; hinged limb (`collideConnected=false`) not self-clamped | Sleeping target woken & accelerated; hinged limb (`collideConnected=false`) not self-clamped | PASS |
| **RCCD-10** | Exact bitwise parity `serial == T=1,2,4,8`: `0x2431e1288190d111` | Exact bitwise parity `serial == T=1,2,4,8`: `0x9efebbf90f195e6f` | PASS |
| **DYN-9 (compat)** | `finalX=0.6999` (expected `~0.7000`) | `finalX=0.7011` (expected `~0.7000`) | PASS |

---

## 3. Benchmark Results (`rotational_ccd_blades`)

Measured via `benchmarks/bench_suite.nim` (`-d:release -d:nimAllocStats --mm:arc --threads:on --frames:60 --warmup:10 --alloc-audit --validate-hashes --threads:1,2,4,8`):

| Benchmark | Precision | Threads | Med (ms/step) | p95 (ms) | Steps/s | Allocs/step | 64-bit Hash |
|---|---|---:|---:|---:|---:|---:|---|
| `rotational_ccd_blades` | `f32` | 1 (serial) | 0.1020 | 0.1640 | 9,806.5 | **0.00** | `25283ED71D960AC3` |
| `rotational_ccd_blades_par` | `f32` | 1 | 0.1031 | 0.1589 | 9,695.2 | **0.00** | `25283ED71D960AC3` |
| `rotational_ccd_blades_par` | `f32` | 2 | 0.1029 | 0.1597 | 9,720.9 | **0.00** | `25283ED71D960AC3` |
| `rotational_ccd_blades_par` | `f32` | 4 | 0.0961 | 0.1527 | 10,409.3 | **0.00** | `25283ED71D960AC3` |
| `rotational_ccd_blades_par` | `f32` | 8 | 0.0958 | 0.1622 | 10,435.0 | **0.00** | `25283ED71D960AC3` |
| `rotational_ccd_blades` | `f64` | 1 (serial) | 0.2219 | 0.3383 | 4,505.8 | **0.00** | `4B8B0092FEE10955` |
| `rotational_ccd_blades_par` | `f64` | 1 | 0.2220 | 0.3505 | 4,504.0 | **0.00** | `4B8B0092FEE10955` |
| `rotational_ccd_blades_par` | `f64` | 2 | 0.1567 | 0.2473 | 6,382.7 | **0.00** | `4B8B0092FEE10955` |
| `rotational_ccd_blades_par` | `f64` | 4 | 0.1449 | 0.2278 | 6,901.2 | **0.00** | `4B8B0092FEE10955` |
| `rotational_ccd_blades_par` | `f64` | 8 | 0.1397 | 0.2378 | 7,156.2 | **0.00** | `4B8B0092FEE10955` |

---

## 4. Cartograph Reuse, Maintenance & Extraction

- **Reused:** `universal-quat3d-nim`, `universal-aabb3d-nim`, `universal-dynamic-bvh3d-nim`, `universal-static-bvh3d-nim`, `universal-heightfield3d-nim`, `universal-radix-sort64-nim`.
- **Updated & checked in:** `universal-gjk-epa3d-nim` **v1.1.1** (scale-aware `pointOutsidePlane` coplanar-tetrahedron fix + regression test, `cartograph validate` + `cartograph checkin --bump patch`).
- **Extracted & checked in:** `universal-rotational-ccd3d-nim` **v1.0.0** (`cg/universal_rotational_ccd3d_nim/`, self-contained zero-alloc generic `TriShape`, `gjkClosestDirect`, `RigidMotion`, `computeAxisRadius`, `computeAxisBounds`, `sweptRotationalAabb`, `toiQApca`, validated & checked in).

---

## 5. Open Questions Discovered in Cycle 51

1. **Speculative-contact vs TOI-pose interaction for high-speed `ccdEnabled` bodies:** When `speculativeMargin > 0` and `relDisp` is large, `evalNarrowPairMulti` expands `pairSpec = max(speculativeMargin, relDisp)`, allowing `TGS_Soft` to solve a speculative contact at the start-of-step `t = 0` pose before rotational CCD reaches the true TOI pose. Consider capping `pairSpec` to `cfg.speculativeMargin` for `ccdEnabled` pairs so exact TOI poses govern high-speed rotational impacts.
2. **Parallel Pass-1 Q-APCA dispatch for large CCD scenes:** Currently `runRotationalCcd` runs serially inside `finishStepPostSolve` (matching `step` and `stepParallel` bitwise). For scenes with hundreds of simultaneous `ccdEnabled` fast bodies, Pass-1 `evalCcdPair` calls are embarrassingly parallel over `ccdPairs` and can write to per-pair slots before deterministic compaction + sort.
