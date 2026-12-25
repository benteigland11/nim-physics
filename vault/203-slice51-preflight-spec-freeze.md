# Cycle 202 (Slot 2 — Build Slice 51 Pre-Flight Spec Freeze, Odd Hardening Track): Cartograph Shadow-Widget Deduplication Wave 4 (Final Fluid Trio -> 44/44 = 100% Live)

*Date:* 2026-12-25 (UTC-6) / 2026-12-25 UTC  
*Cycle:* 202 (Slot 2 of 4)  
*Track:* Odd Hardening, Usability, Performance & External Validation (Build Slice 51)  
*Predecessors:* Note 201 (Cycle 200 Slot 0 Wave 4 audit), Note 202 (Cycle 201 Slot 1 live prototypes)

---

## 1. Cartograph Registry Audit & Live `cartograph validate` Pre-Flight

Searched `.cartograph/departments/` (only `woodworking`; no physics department) and `.cartograph/library/` (`rg -L -i "rheology|pbf|fluid|coupling|acoustic"` across `widget.json`). Confirmed the 3 deferred fluid shadow widgets are the exact matches for Wave 4, with no competing/duplicate widgets in the library:

| Widget ID | Current Ver | Slice 51 Target Ver | Pre-Flight `cartograph validate` | Upgrade Summary |
|---|---|---|---|---|
| `universal-rheology3d-nim` | `1.19.0` | **`1.20.0`** | **PASS** (`/tmp/c202/widgets/universal_rheology3d_nim`, 0 errors, 4 pre-existing constant warnings) | Append `scatteringSigma`, `asymmetryG`, `wsgg` to `ParticipatingMediaDef[T]`; 4-way `hasParticipatingP1`; `rheoQuatNormalize[T]` + `symMat3FromPrincipal` + `solveAnisoDarcyForchheimerPrincipal` parity; add 2 v1.20.0 unit tests (`pmkGrayUniform` 4-way P1 check; non-unit & near-zero `q` parity in `f64`/`f32`). |
| `universal-pbf-fluid3d-nim` | `1.20.0` | **`1.20.0` (unchanged)** | **PASS** (`cg/universal_pbf_fluid3d_nim`, 0 errors, 1 pre-existing constant warning) | Reused unchanged: `rebuildFluidGrid`, `rebuildFluidGridSoa`, `reserveSlab` are already exported; pointer-cast views over layout-identical `FluidHashGrid[T]` and `FluidSlabNeighbors`. |
| `universal-fluid-coupling3d-nim` | `1.21.0` | **`1.22.0`** | **PASS** (`/tmp/c202/widgets/universal_fluid_coupling3d_nim`, 0 errors, 2 pre-existing constant warnings) | Add zero-alloc `computeMeanFcCloudBandAttenuationArrays[T: SomeFloat](nx, ny, nz, nBands, cellActive, alphaBand, mAttenOut)`; add v1.22.0 unit test (`f64` & `f32`, active/inactive cells, negative clamping, empty grid, exact parity with `computeMeanFcCloudBandAttenuation`). |

---

## 2. Frozen `src/` Module API Specs & Compile-Time Layout Guards

All 3 files enforce zero `../cg/` paths, `from cg/<widget>/src/<lib> as cg<Alias> import nil`, and compile-time `static: doAssert sizeof/offsetOf` guards across **both `float64` and `float32`**:

1. **`src/nim_physics/fluid/rheology.nim` (`5,416 -> ~165 LOC`, `-97.0%`):**
   - Import/export hygiene (Trap W4-T1): `import cg/universal_rheology3d_nim/src/rheology3d_lib except ...` + `from cg/universal_rheology3d_nim/src/rheology3d_lib as cgRh import nil` + `export rheology3d_lib except ...` (exact exclusion list: `RheoVec3`, `RheoQuat`, `DarcyPorousDef`, `defaultDarcyPorous`, `evalCarmanKozenyAlpha`, `evalConstantPorousCoeffs`, `evalBoussinesqAccel`, `evalMarangoniStressTensor`, `accumInterfacialCssTensor`, `evalTripleLineYoungForce`, `solveImplicitDarcyForchheimer`, `symMat3FromPrincipal`, `solveAnisoDarcyForchheimerCoupled`, `solveAnisoDarcyForchheimerPrincipal`, `evalVaporBuoyancyAccel`, `evalLocalFluidPressure`, `evalSecondaryBjerknesTransientPair`, `evalSecondaryBjerknesHarmonicPair`).
   - Keep `DarcyPorousDef[T]` (Trap W4-T2: `Vec3[T]`/`Quat[T]` fields, no `seq`/`string`) with `static:` `sizeof` and `offsetOf` guards (`permPrincipal`, `permOrientation`, `deformPullback`) for **both `float64` and `float32`**, plus `sizeof(Vec3[T]) == sizeof(cgRh.RheoVec3[T])` and `sizeof(Quat[T]) == sizeof(cgRh.RheoQuat[T])`.
   - Inline wrappers for the 3 `DarcyPorousDef` routines (`cast`), 5 scalar-vs-`Vec3` routines (positional tuple unpacking `r[0], r[1], r[2]`, Trap W4-T3), and 7 `Vec3`/`Quat` adapter routines.
2. **`src/nim_physics/fluid/pbf_solver.nim` (`9,330 -> ~9,250 LOC`, `-80 LOC`):**
   - `from cg/universal_pbf_fluid3d_nim/src/pbf_fluid3d_lib as cgPbf import nil`.
   - `static:` `sizeof`/`offsetOf` guards for `FluidHashGrid[T]` vs `cgPbf.FluidHashGrid[T]`, `FluidSlabNeighbors` vs `cgPbf.FluidSlabNeighbors`, and `Vec3[T]` vs `cgPbf.PbfVec3[T]` (`f64` & `f32`).
   - Pointer-cast views delegating `rebuildFluidGrid`, `rebuildFluidGridSoa`, and `reserveSlab` (no value `cast` on `seq`-bearing structs). Retain 5-line inline `hashCellPow2` (unexported in widget) and all parallel solver/`PbfFluidSystem`/`fluidStateHash` code in `src/`.
3. **`src/nim_physics/fluid/multiphysics_world.nim` (`8,884 -> ~8,854 LOC`, `-30 LOC`):**
   - `from cg/universal_fluid_coupling3d_nim/src/fluid_coupling3d_lib as cgFc import nil`.
   - `static:` `sizeof`/`offsetOf` guards for `AcousticVoxelGrid[T]` vs `cgFc.FcAcousticVoxelGrid[T]` and `Vec3[T]` vs `cgFc.FcVec3[T]` (`f64` & `f32`).
   - Delegate `packSaWarmKey`, `rasterizeBubbleCloudToAcousticGrid` (preserving the `nf == 0 or f.vaporFrac.len != nf` early-zeroing guard), and `computeMeanCloudBandAttenuation` (via `cgFc.computeMeanFcCloudBandAttenuationArrays`).
   - **Explicit retention (Trap W4-T4):** Keep `ddaAcousticPath`, `ddaAcousticPathMultiBand`, and `ddaAcousticPathMultiSegment` in `src/` to preserve bit-exact `f32` determinism (widget performs `float64(probePos) - float64(srcPos)`, drifting `442/500` `f32` rays by up to `2.16e-6`).

---

## 3. Packaging & External Consumer Pre-Flight (`nimble verify_pkg`)

Verified on an isolated git clone (`/tmp/c202/repo_clone/`) with the full Wave 4 overlay applied:
- **`nimble verify_pkg` — ALL 3 MODES PASS (git status unchanged):**
  - `local`: `VERIFY_PKG_CONSUMER_OK y=0.4997238997745793 begins=1 hits=1 morton=53 hash=11564594493944467145 islands=2`
  - `git-url`: `VERIFY_PKG_CONSUMER_OK y=0.4997238997745793 begins=1 hits=1 morton=53 hash=11564594493944467145 islands=2`
  - `develop`: `VERIFY_PKG_CONSUMER_OK y=0.4997238997745793 begins=1 hits=1 morton=53 hash=11564594493944467145 islands=2`
- **External fluid consumer (`/tmp/c202/ext_fluid_consumer.nim`):** `import nim_physics` + `import nim_physics/fluid/[rheology, pbf_solver, multiphysics_world]` exercising `defaultParticipatingMedia`, `hasParticipatingP1`, `defaultDarcyPorous`, `symMat3FromPrincipal`, `packSaWarmKey`, and `rebuildFluidGrid` compiled and ran cleanly (**`EXT_FLUID_CONSUMER_OK`**, 0 errors, 0 symbol ambiguities).

---

## 4. Frozen Gate 4 Update & Slice 51 Verification Suite (`S51-1..S51-6`)

### 4.1 Gate 4 Ledger Update (`tests/test_slice39_packaging_and_dedup.nim`)
- Move `universal_rheology3d_nim`, `universal_pbf_fluid3d_nim`, and `universal_fluid_coupling3d_nim` from `ExpectedDeferred` into `ExpectedActiveSrc`.
- Assert `activeSrc.len == 43`, `benchImported == true`, `deferred.len == 0`, achieving **44 total = 43 active `src/` + 1 bench = 44 live-imported (100.0%), 0 deferred**.

### 4.2 `tests/test_slice51_shadow_dedup_wave4.nim` (6 Gates, `f64` & `f32`, ARC & ORC)
- **`S51-1` Static Zero-Duplication, Import Hygiene & Layout Guards:**
  - Verify `from cg/<widget>/src/<lib> as cg<Alias> import nil` in all 3 files and zero `../cg/` imports anywhere under `src/`.
  - Verify `static: doAssert sizeof(...)` and `offsetOf(...)` layout guards for both `float64` and `float32`.
  - Anti-token-import assertions: `rheology.nim` line count `<= 220 LOC`; removed shadow body markers absent from `rheology.nim` (`evalBinghamViscosity`, `buildGrayBodyExchangeMatrixZeroAlloc`, `stepFlakePbe`, `evalCarmanKozenyAlpha` body), `pbf_solver.nim` (inline `rebuildFluidGrid` counting-sort loop), and `multiphysics_world.nim` (inline `rasterizeBubbleCloudToAcousticGrid` voxel loop & `computeMeanCloudBandAttenuation` accumulation loop).
- **`S51-2` `rheology.nim` Adversarial Sweep (`f64` & `f32`):**
  - Non-unit and near-zero quaternions in `symMat3FromPrincipal` & `solveAnisoDarcyForchheimerPrincipal`, 4-way `hasParticipatingP1`, `DarcyPorousDef` `Vec3`/`Quat` wrappers, `evalBoussinesqAccel`, `evalMarangoniStressTensor`, `evalTripleLineYoungForce`, and `0 B` steady-state allocations.
- **`S51-3` `pbf_solver.nim` Grid/Slab Adversarial Sweep (`f64` & `f32`):**
  - Empty (`N=0`), collocated (`N=500`), random (`N=2,000`), and far-origin (`1e4 m`) `rebuildFluidGrid`/`rebuildFluidGridSoa`/`reserveSlab` invariants and `0 B` steady-state allocations across repeated rebuilds.
- **`S51-4` `multiphysics_world.nim` Acoustic/Key Adversarial Sweep (`f64` & `f32`):**
  - `packSaWarmKey` collision-free packing; `rasterizeBubbleCloudToAcousticGrid` (empty, mismatched `vaporFrac`, active bubble cloud); `computeMeanCloudBandAttenuation` (empty, active/inactive cells, negative `alphaBand` clamping, multi-band); `0 B` steady-state allocations.
- **`S51-5` End-to-End `PbfFluidSystem[T].step()` & `stepParallel(T=1,2,4,8)` Determinism (`f64` & `f32`):**
  - 512-particle dam break across serial and `T=1,2,4,8` verifying bit-exact `fluidStateHash` (`S==T1==T2==T4==T8`, matching Note 202 hashes `2C95F050892CEC7D` f64 / `E5A1E3AE6DF2044D` f32) and `0 B` steady-state allocations.
- **`S51-6` End-to-End `MultiPhysicsWorld[T].step()` Coupled Determinism (`f64` & `f32`):**
  - Coupled 6-way multiphysics fluid-solid-thermal-acoustic scene verifying bit-exact `multiPhysicsStateHash` parity across repeated runs and `0 B` steady-state allocations.

---

## 5. Slot 3 Execution Order (Cycle 203 — Build Slice 51)

1. Upgrade `cg/universal_rheology3d_nim` to **v1.20.0** (source + v1.20.0 tests + `widget.json`), run `cartograph validate cg/universal_rheology3d_nim`, and `cartograph checkin`.
2. Upgrade `cg/universal_fluid_coupling3d_nim` to **v1.22.0** (source + v1.22.0 tests + `widget.json`), run `cartograph validate cg/universal_fluid_coupling3d_nim`, and `cartograph checkin`.
3. Apply the frozen Wave 4 migrations to `src/nim_physics/fluid/{rheology,pbf_solver,multiphysics_world}.nim`.
4. Update Gate 4 in `tests/test_slice39_packaging_and_dedup.nim` (**44/44 = 100%, 0 deferred**) and add `tests/test_slice51_shadow_dedup_wave4.nim`.
5. Run full verification gates: `nimble test` (52/52 suites), `--mm:orc` on `test_slice51`, `nimble bench_allocs` (`0.00` allocs/step), `nimble bench --validate-hashes`, `nimble examples`, and `nimble verify_pkg` (3/3 modes).
6. Record results in `vault/204-slice51-shadow-dedup-wave4-build.md`, update `INDEX.md`, `ARCHITECTURE.md`, `OPEN_QUESTIONS.md`, increment `cycle` and `builds_completed` in `CYCLE_STATE.json`, and commit locally on `main`.
