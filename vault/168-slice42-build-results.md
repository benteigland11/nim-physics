# 168 — Build Slice 42 Results: 3D MLS-MPM Elastoplasticity & Two-Way `PhysicsWorld[T]` Coupling (Cycle 167, Slot 3)

**Date:** 2026-12-24 (UTC) / 2026-12-24 (UTC-6)  
**Cycle:** 167 (Slot 3 — Build Wake, Even Creative Physics Exploration Track)  
**Build Slice:** 42 (Complete)  
**Frozen Spec:** `vault/167-slice42-preflight-spec-freeze.md`

---

## 1. Summary of Deliverables

1. **NEW Cartograph Widget `universal-mls-mpm3d-nim` v1.0.0 (`cg/universal_mls_mpm3d_nim/`):**
   - Zero external dependencies, generic `T: SomeFloat`, self-contained `MpmVec3[T]`, `MpmMat3[T]`, `MpmQuat[T]`.
   - Zero-allocation exact signed 3×3 SVD (`signedSvd3`) with stack arrays and template helpers guaranteeing `det(U) == det(V) == +1` and `S.x >= S.y >= |S.z|`.
   - Four elastoplastic constitutive models (`mmkElastic` fixed-corotated, `mmkSnow` Stomakhin hardening, `mmkSand` Klár Drucker–Prager Hencky plasticity, `mmkVonMises` associative $J_2$ plasticity) via 1-SVD/step post-G2P `projectAndComputeTau` caching `particleTau`.
   - Timestamped active-node dense grid `MpmCore[T]`, particle builders (`addParticleBox`, `addParticleSphere`, `addParticleCylinder`), CFL substep estimator (`computeCflSubsteps`), split-phase stepping (`p2gAndGridGravity`, `applyDomainBoundaries`, `g2pAndUpdateStress`, `stepMpmCore`), and momentum/KE diagnostics.
   - Validated via `cartograph validate cg/universal_mls_mpm3d_nim` (**PASS**) and registered via `cartograph checkin` (**v1.0.0 registered**).
   - Gate 4 Cartograph ledger (`tests/test_slice39_packaging_and_dedup.nim`) updated to **39 total = 20 active `src/` + 1 bench = 21 live-imported, 18 deferred**.

2. **Thin Engine Adapter & `PhysicsWorld[T]` Lockstep Integration:**
   - `src/nim_physics/soft/mls_mpm.nim`: live-imports `cg/universal_mls_mpm3d_nim/src/mls_mpm3d_lib` with zero shadow duplication; adds `MlsMpmSystem[T]` with pre-allocated rigid-coupling snapshot buffers (`snapPos`, `snapRot`, `snapInvIW`, `snapWoke`), `Vec3[T]`/`Mat3[T]`/`Quat[T]` builders, exact `convexShapeSdfWorld` & `heightFieldSdfWorld`, and `hashMpmSystem` (reusing `universal-fp-state-hash-nim` via `determinism.nim`).
   - Re-exported from `src/nim_physics.nim`.
   - `src/nim_physics/dynamics/world.nim`: added `mpmSystems*: seq[MlsMpmSystem[T]]`, `addMlsMpmSystem*`, and `stepMlsMpmSubstep*` (CFL sub-substepping, live `deltaPos`/`deltaRotVec` pose snapshot, `isSensor` & `collisionMask` filtering, `ckConvex` + `ckCompound` union SDF + world-transformed O(1) `ckHeightField` SDF, deferred `wakeIslandOf`), hooked at all **7** substep sites in `step()` and `stepParallel()`, guarded at the island-parallel fast-path (`and w.mpmSystems.len == 0`), and conditionally hashed in `worldStateHash()` only when `w.mpmSystems.len > 0`.

3. **Runnable Example & 10-Gate Test Suite:**
   - `examples/mls_mpm_granular_coupling.nim`: 3D Drucker–Prager granular column collapsing onto a sloped `HeightField` terrain and pushing a dynamic rigid box (328 particles, sand `meanX: 0.3812 m -> 0.4510 m`, rigid box `|disp|=0.0398 m`, MPM KE `peak=2.8493 J, final=0.0008 J`).
   - `tests/test_slice42_mls_mpm3d.nim`: all 10 gates (`S42-1` .. `S42-10`) in both `float64` and `float32` (20/20 `[OK]`).

---

## 2. Exact Verification Results

| Gate / Command | Result | Key Measured Numbers |
| :--- | :--- | :--- |
| `cartograph validate` & `checkin` | **PASS** | `universal-mls-mpm3d-nim` v1.0.0 registered; Gate 4 ledger `39 = 20 src/ + 1 bench (21 live) + 18 deferred` |
| `test_slice42_mls_mpm3d` (`--mm:arc -d:release -d:nimAllocStats`) | **PASS (20/20)** | `S42-1`: 1,059 SVD cases/precision; `S42-9` (`phi=20/30/40°`): runout `0.888 -> 0.704 -> 0.555`, `H95: 0.0373 -> 0.0514 -> 0.0667 m`, `theta: 11.2° -> 16.8° -> 23.2°`; `S42-10`: `(allocCount: 0, deallocCount: 0)`, `S==T1==T4==T8` hash `0xfa242a4782556a71` (f64) / `0x4942aac59dad2a43` (f32) |
| `test_slice42_mls_mpm3d` (`--mm:orc -d:release -d:nimAllocStats`) | **PASS (20/20)** | Bit-exact `ARC == ORC`: `0xfa242a4782556a71` (f64) / `0x4942aac59dad2a43` (f32), `(allocCount: 0, deallocCount: 0)` |
| `nimble test` (full suite) | **PASS** | **43/43 test files**, **640 `[OK]`**, **0 `[FAILED]`** |
| `nimble examples` | **PASS** | **6/6 examples** (`box_stack`, `cosserat_rod`, `falling_boxes`, `fluid_dam_break`, `mls_mpm_granular_coupling`, `ragdoll`) |
| `nimble verify_pkg` | **PASS** | All 3 modes (`local`, `git-url`, `develop`) passed with `git status unchanged` |

---

## 3. Files Touched

- `cg/universal_mls_mpm3d_nim/{widget.json,mls_mpm3d.nimble,src/mls_mpm3d_lib.nim,tests/test_mls_mpm3d.nim,examples/example_usage.nim}` (NEW Cartograph widget)
- `src/nim_physics/soft/mls_mpm.nim` (NEW thin adapter)
- `src/nim_physics.nim` (re-export `mls_mpm`)
- `src/nim_physics/dynamics/world.nim` (`mpmSystems`, `addMlsMpmSystem`, `stepMlsMpmSubstep`, 7 substep hooks, island-parallel guard, conditional `worldStateHash`)
- `examples/mls_mpm_granular_coupling.nim` (NEW runnable example)
- `tests/test_slice42_mls_mpm3d.nim` (NEW 10-gate test suite)
- `tests/test_slice39_packaging_and_dedup.nim` (Gate 4 Cartograph ledger -> 39 total / 21 live)
- `vault/{168-slice42-build-results.md,INDEX.md,ARCHITECTURE.md,OPEN_QUESTIONS.md,CYCLE_STATE.json}`

---

## 4. Open Questions & Next Cycle

- **Next Odd Slice (Build Slice 43 — Hardening, Usability, Performance & External Validation Track):** Hardening Backlog Item #3 — small-body CCD tunneling & 8-thread scaling regression.
- **Future MPM Enhancements (Creative Track backlog):** Parallel multi-threaded P2G/G2P scatter-gather (thread-local tile reduction or deterministic atomic-free coloring) for $> 50	ext{k}$ particle scenes, and `ckTriMesh` BVH-accelerated SDF coupling for arbitrary static meshes.
