# Cycle 195 (Slot 3 — Build Slice 49): Cartograph Shadow-Widget Deduplication Wave 3 (Collision & Articulation)

- **Cycle:** 195 (Slot 3 of 4 — Build Wake)
- **Date:** 2026-12-25 (UTC-6) / 2026-12-25 UTC
- **Track:** Odd Hardening, Usability, Performance & External Validation — Build Slice 49
- **Predecessors:** Note 193 (Slot 0 audit), Note 194 (Slot 1 live prototypes, allocs & codegen), Note 195 (Slot 2 pre-flight spec freeze)
- **Status:** SHIPPED & VERIFIED (committed locally on `main`; not pushed).

---

## 1. What Was Built

Executed the frozen Wave 3 Cartograph shadow-widget deduplication plan (Note 195) across **6 collision and articulation widgets** and **7 `src/` files**, raising live Cartograph coverage from **34/43 (79.1%) -> 40/43 (93.0%)** and cutting deferred shadow widgets from **9 -> 3** (leaving only the Wave 4 fluid trio: `universal-rheology3d-nim`, `universal-pbf-fluid3d-nim`, `universal-fluid-coupling3d-nim`):

### 1.1 Cartograph Widget Manifest (2 Unchanged Reuses + 4 Minor v1.2.0 Upgrades)

All 4 upgraded widgets were validated via `cartograph validate`, checked into `.cartograph/library/universal/`, and installed into `cg/` (`cartograph status`: 43 installed, 0 outdated, 0 modified):

| # | Widget ID | Version | Status | Summary |
|---:|---|---|---|---|
| 1 | `universal-static-bvh3d-nim` | `1.0.0` | Reused unchanged | Delegated via compile-time `sizeof`/`offsetOf`-guarded pointer-cast in-place views (zero seq copy). |
| 2 | `universal-heightfield3d-nim` | `1.0.0` | Reused unchanged | Delegated via layout-guarded pointer-cast views; engine-specific `toStaticTriMesh` kept in `src/`. |
| 3 | `universal-gjk-epa3d-nim` | `1.1.1 -> 1.2.0` | Upgraded & checked in | Added zero-closure `SupportCtxFn[T]` (`nimcall` + `pointer` ctx), `gjkClosestPointsCtx`, `epaPenetrationCtx`; kept v1.1.1 closure APIs via `closureSupportShim`. |
| 4 | `universal-rotational-ccd3d-nim` | `1.1.0 -> 1.2.0` | Upgraded & checked in | Aligned `normalize`/`inverse`/`quatFromRotationVector`/`tryNormalize` with `quat3d`/`vec3` semantics; exported 4 zero-copy `mixin` bridges (`bridgeEvalTransform`, `bridgeGjkClosestDirect`, `bridgeToiQApca`, `bridgeSweptRotationalAabb`). |
| 5 | `universal-dynamic-bvh3d-nim` | `1.1.0 -> 1.2.0` | Upgraded & checked in | Added node accessors, `queryAabbInto`, `queryAabbLeaves`, `queryLeafRangeInto[T, P]`, `queryPairsUnsortedInto[T, P]`, `queryPairsWithSort[T, P]` writing directly into `seq[BodyPair]` without triggering `OverlapPair.<` under `import nil`. |
| 6 | `universal-featherstone-aba-nim` | `1.1.0 -> 1.2.0` | Upgraded & checked in | Added 4 layout-verified `cast` tree-bridge procs (`bridgeComputeAba`, `bridgeComputeRnea`, `bridgePropagateUpSingle`, `bridgeQuerySpatialImpulseResponse`) + full `spatial.nim` delegation. |

### 1.2 Migrated `src/` Modules & Shadow LOC Reduction

Every migrated file uses exact `from cg/<widget>/src/<lib> as cg<Alias> import nil` hygiene (zero `../cg/` imports, zero unqualified `cg` symbol leakage) and compile-time `static: doAssert sizeof/offsetOf` layout guards where pointer/type casts bridge engine structs:

| File | Added | Removed | Net Δ | Post-Migration LOC |
|---|---:|---:|---:|---:|
| `src/nim_physics/collision/static_bvh.nim` | +48 | −520 | **−472** | 119 |
| `src/nim_physics/collision/heightfield.nim` | +42 | −263 | **−221** | 126 |
| `src/nim_physics/collision/gjk_epa.nim` | +82 | −754 | **−672** | 196 |
| `src/nim_physics/collision/rotational_ccd.nim` | +119 | −422 | **−303** | 332 |
| `src/nim_physics/collision/broadphase.nim` | +48 | −354 | **−306** | 186 |
| `src/nim_physics/dynamics/spatial.nim` | +53 | −151 | **−98** | 127 |
| `src/nim_physics/dynamics/articulation.nim` | +88 | −250 | **−162** | 1,290 |
| **Total (7 files)** | **+480** | **−2,714** | **−2,234 (−48.5%)** | **2,376** |

### 1.3 Tests & Ledger Updates

- **`tests/test_slice39_packaging_and_dedup.nim`:** Updated Gate 4 Cartograph ledger to **43 total = 39 active `src/` + 1 `bench` = 40 live-imported (93.0%), 3 deferred**.
- **`tests/test_slice49_shadow_dedup_wave3.nim`:** Added 7-gate verification suite (`S49-1`..`S49-7`) exercising both `float32` and `float64`:
  - `S49-1`: Static zero-duplication, import hygiene, and `static: doAssert sizeof/offsetOf` layout guards across all 7 migrated files.
  - `S49-2`: Static BVH & heightfield adversarial sweep (degenerate/empty/single-tri/random-soup meshes, truncated AABB buffers, anisotropic heightfields, `1e4 m` origins, active-edge masks, `toStaticTriMesh` raycast parity).
  - `S49-3`: GJK/EPA adversarial sweep (all shape kinds, convex margins, 20:1 aspect ratios, `1e4 m` offsets, `gjkClosestShapes`, closure backward compatibility).
  - `S49-4`: Rotational CCD adversarial sweep (hulls with `localXf`, `TriShape` both orders, fast spheres vs thin walls — 0 tunneling).
  - `S49-5`: Dynamic BVH broadphase 500-proxy churn, `queryAabbLeaves == queryAabb`, and parallel `queryLeafRange == queryPairs` parity.
  - `S49-6`: Featherstone spatial algebra & articulation ABA/RNEA/impulse sweep (fixed & floating bases, branching ragdolls, all 4 joint kinds, `dtImplicit`, `RNEA(ABA) == tau`, impulse-response symmetry & SPD).
  - `S49-7`: End-to-end `PhysicsWorld[T].step()` & `stepParallel(T=1,4,8)` bitwise `worldStateHash` parity on a multi-feature world (TriMesh + HeightField + convex/compound + rotational CCD + DynamicBvh + Featherstone + cloth).

---

## 2. Verification Results (All Hard Gates Green)

| Gate | Command / Config | Result |
|---|---|---|
| Full test suite (`--mm:arc`) | `nimble test` | **50/50 suites PASS (`750 [OK]`, `0 [FAILED]`)** |
| Wave 3 & CCD/Scaling (`--mm:orc`) | `nim c -r --mm:orc` on `test_slice49_shadow_dedup_wave3` & `test_slice43_ccd_and_scaling` | **PASS**; CCD-1 **0/256 tunneled, 0 deep-pen** (`f32` & `f64`); CCD-2 **0/144 tunneled** (`f32` & `f64`); `box_pile` `T8/T4 = 0.88x`, `soft_snh_cube(n=8)` `T8/T4 = 0.91x` |
| Allocation audit (`-d:release -d:nimAllocStats`) | `nimble bench_allocs` | **162/162 rows = `0.00` Allocs/step**, `--validate-hashes` PASS |
| Release benchmark suite (`-d:release --mm:arc`) | `nimble bench` | **162/162 rows PASS**, `--validate-hashes` PASS (bitwise `T=1,2,4,8` parity on all parallel scenes) |
| Runnable examples | `nimble examples` | **9/9 PASS** |
| Clean packaging & external consumer | `nimble verify_pkg` | **3/3 modes PASS** (local install, git-URL install, `nimble develop`, git status unchanged) |

### Key Release Benchmark Spot Checks (`nimble bench`, `-d:release --mm:arc`)

| Scene | Precision | Median (ms) | Hash (`T=1..8` bitwise identical) |
|---|---|---:|---|
| `bvh_scaling_256 / 1024 / 4096 (T=1)` | f32 | 0.0740 / 0.5011 / 2.8464 | `BE6D987409AD6F51` / `835CD1BD900B47E8` / `1EE147D47D25B3D3` |
| `bvh_scaling_256 / 1024 / 4096 (T=1)` | f64 | 0.0595 / 0.5609 / 2.8673 | `BE6D987409AD6F51` / `835CD1BD900B47E8` / `E75BD5D5CACCD446` |
| `rigid_ragdolls_8x6 (T=1 / T=4 / T=8)` | f32 | 0.2977 / 0.1699 / 0.1527 | `81E47D05938640CD` |
| `rigid_ragdolls_8x6 (T=1 / T=4 / T=8)` | f64 | 0.3324 / 0.1806 / 0.1629 | `3FE36651FA91DE38` |
| `articulation_ragdolls_8_par (T=1 / T=8)` | f32 | 0.8786 / 0.8742 | `BF44EBB20785D181` |
| `articulation_ragdolls_8_par (T=1 / T=8)` | f64 | 1.0112 / 1.0848 | `52F743068321379F` |
| `terrain_heightfield_16b (T=1)` | f32 / f64 | 0.2944 / 0.2811 | `82C5F7485D697160` / `350159BA935F9037` |
| `compound_tables_8_par (T=1 / T=8)` | f32 / f64 | 0.0612->0.0607 / 0.0596->0.0613 | `8BC153E79DA58537` / `25F8A94A4070453C` |
| `ccd_small_bullets (T=1)` | f32 / f64 | 0.1548 / 0.1506 | `7CA72A1D9E94A616` / `FFC4AAC70074B5BF` |
| `multiphysics_world_6way (T=1)` | f32 / f64 | 0.5070 / 0.4892 | `6B711DF2C3531030` / `7A2F648FC28F32A4` |

---

## 3. Next Focus

- **Cycle 196 (Slot 0 — Build Slice 50, Even Creative Physics Track):** Select the next ambitious 3D physics capability (creative exploration track).
- **Next Odd Hardening Slice (Build Slice 51):** **Wave 4 Fluid Trio** (`universal-rheology3d-nim`, `universal-pbf-fluid3d-nim`, `universal-fluid-coupling3d-nim`) to reach **43/43 (100%) live Cartograph coverage**.
