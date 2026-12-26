# Note 220 — Cycle 219 (Slot 3, Build Slice 55): `world.nim` 3-Kernel Substep Unification, All-Joint `enableWarmStarting = false` Determinism & `restitutionTeamWorker`

**Date:** 2026-12-26  
**Cycle:** 219 (Slot 3 — Odd Hardening, Usability, Performance & External Validation Track)  
**Build Slice:** 55 (builds_completed: 54 -> 55)  
**Prior Notes:** Note 217 (Cycle 216 — 8-site audit & Bugs #1–#5), Note 218 (Cycle 217 — all-6-joint warm-leak & restitution audit), Note 219 (Cycle 218 — frozen spec & Traps T1–T6)

---

## 1. What Was Built

Implemented Build Slice 55 strictly per the frozen specification in Note 219 across 2 source files and 1 new verification suite (zero public struct layout or binary snapshot format changes):

1. **`src/nim_physics/dynamics/joints.nim` (+21 LOC -> 1,177 LOC):**
   - Added `resetOneJointImpulses*[T: SomeFloat](j: var JointState[T])` and `resetJointImpulses*[T: SomeFloat](joints: var openArray[JointState[T]])` (`{.inline.}`, zero heap allocations).
   - Clears all 9 per-substep warm-started impulse accumulators (`distImpulse`, `linImpulse`, `angImpulse`, `angImpulse1`, `angImpulse2`, `motorImpulse`, `limitImpulse`, `swingLimitImpulse`, `twistLimitImpulse`) while preserving the 4 frame-level breakable-joint fields (`frameLinImpulse`, `frameAngImpulse`, `lastForce`, `lastTorque`) so break thresholds remain substep-invariant (Trap T4).

2. **`src/nim_physics/dynamics/world.nim` (+252 / -627 = -375 LOC net -> 6,646 LOC):**
   - Deleted 198 LOC of dead/redundant internal `runColorPhaseParallel` / `colorScalarWorker` / `colorSimdWorker` / `ColorScalarTaskCtx` / `ColorSimdTaskCtx` machinery while preserving `ParallelWorldConfig.minColorBucketParallel*: int` for external API compatibility (Trap T5).
   - Extracted single-source-of-truth helpers: `SerialContactMode`, `resolveSerialContactMode[T]`, `hasActivePreSolveFields[T]`, `stepPreSolveFieldsSubstep[T]`, `hasActivePostSolveSubsystems[T]`, `stepPostSolveSubsystemsSubstep[T]`, `canRunIslandParallel[T]`, `runSerialNarrowphase[T]`, `prepareIslandsAndColors[T]`, and `partitionIslandsForParallel[T]` (skipped when `T == 1` or coupled subsystems are active).
   - Collapsed all 8 duplicated TGS_Soft substep sites into 3 unified execution kernels:
     - **Kernel 1 (`runSerialSubsteps[T]`):** Replaces all 6 serial/fallback substep loops in `step` and `stepParallel`, owning Wide-4 pack/unpack for `scmColoredSimd` (Trap T3) and resetting both contact and joint impulses when `not enableWarmStarting`.
     - **Kernel 2 (`substepTeamWorker[T]` + `restitutionTeamWorker[T]`):** Unified the 5 separate pre-solve field barriers into a single `hasActivePreSolveFields()` barrier; gated the `not enableWarmStarting` serial tail on `if hasSerialTail:` so `tid == 0` resets both overflow contacts and `resetJointImpulses(w[].joints)` (Trap T1); added 16-line single-wakeup `restitutionTeamWorker[T]` reusing `runSubstepColorPhase(..., cpRestitution, ...)` with `barPtr[].reset()` immediately before `pool.parallelTeam(restitutionTeamWorker[T], ...)` (Trap T2).
     - **Kernel 3 (`islandTaskWorker[T]`):** Added `else:` branch under `if warmStart:` resetting both `islandContacts[isl]` (`resetContactImpulsesOne`) and `islandJoints[isl]` (`resetOneJointImpulses`) for exact bitwise parity across all 3 solve orders (Trap T6).

3. **`tests/test_slice55_world_substep_unification.nim` (+564 LOC):**
   - Full 7-gate generic `T: SomeFloat` (`float64` & `float32`) end-to-end `step()` / `stepParallel()` verification suite (`S55-1` through `S55-7`).

---

## 2. Measured Verification Results

### 2.1 Slice 55 7-Gate Suite (`tests/test_slice55_world_substep_unification.nim`)
- **S55-1 (36-Cell Determinism Matrix):** `f64` 18/18 cells `0` mismatches + `soColoredScalar == soColoredSimd` `0/6` mismatches; `f32` 18/18 cells `0` mismatches -> **`0/36` mismatches across `S == T1 == T4 == T8`**.
- **S55-2 (All-6-Joint Statelessness under `enableWarmStarting = false`):** All 6 `JointKind`s (`jkDistance`, `jkBallSocket`, `jkHinge`, `jkWeld`, `jkPrismatic`, `jkSwingTwist`) across `epSerial`, `epTeam`, `epIsland` -> `18/18` `f64` and `18/18` `f32` bit-exact `staleHash == freshHash` (`|dp| = 0.000e+00`, `0/36` failures).
- **S55-3 (Breakable-Joint Frame Impulse Preservation):** Across `substeps in [1, 2, 4, 8]` with `warm = false`: `lastForce = 29.430000 N` matching `|frameLin|/dt = 29.430000 N` (`relErr <= 1.207e-16` `f64`, `<= 6.481e-08` `f32`); `0.6 mg` threshold breaks at frame 0 while `1.5 mg` stays intact.
- **S55-4 (Overflow-Color + `restitutionTeamWorker` Parity):** 20/20 `f64` + 20/20 `f32` cases (`maxOv = 2`, odd & even `substeps`/`velIters`, `relax in [true, false]`, `warm in [true, false]`, `soColoredScalar` & `soColoredSimd`): **`0/40` failures**, zero barrier deadlocks.
- **S55-5 (Multi-Field Single-Barrier & Coupled Subsystem Parity):** `em + aero + marine + articulation` across `warm in [true, false]` × 3 solve orders × `f64`/`f32`: **`12/12` `S == T1 == T4 == T8` bit-exact**.
- **S55-6 (Adversarial Parameter Sweep):** `216` sweep points in `f64` + `216` in `f32` (mass ratios `1:1..100:1`, `substeps in [1, 4, 8]`, `velIters in [1, 4, 8]`, `relax in [true, false]`, `warm in [true, false]`): **`0/432` failures**, `worst dynamic minY/scale = 0.2956`, `S == T4` bit-exact on every point.
- **S55-7 (`ARC == ORC` + `-d:nimAllocStats` Zero Allocations):**
  - `--mm:arc -d:release -d:nimAllocStats` and `--mm:orc -d:release -d:nimAllocStats`: **`7/7 [OK]`**, steady-state `allocCount = 0` over 60 frames (team/island/multi-field/serial) in both `f64` and `f32`.
  - Bit-exact `ARC == ORC` hashes:
    - `f64`: `team=0xA1B3CDF4C9ABB76F`, `island=0x8929BCFB3B42A145`, `multifield=0x8772E05B5055B0EF`
    - `f32`: `team=0x4091CEB052077DF6`, `island=0x766042C5CBC3BCDF`, `multifield=0x27AC1DE56FFC17EB`

### 2.2 Full Repository Gates
- **`nimble test`:** **56/56 suites PASS** (`812 [OK]`, `0 [FAILED]`, `0` errors), including `tests/test_slice55_world_substep_unification.nim`.
- **`nimble examples`:** **13/13 examples PASS** (`exit 0`).
- **`nimble verify_pkg`:** **3/3 modes PASS** (`local`, `git-url`, `develop`; `y=0.4997238997745793`, `hash=11564594493944467145`, `snapshot_bytes=2151`, `git status unchanged`).
- **`nimble bench_allocs` (`-d:release -d:nimAllocStats --mm:arc --validate-hashes`):** **184/184 rows `0.00` Allocs/step**, 100% bit-exact hashes matching Note 219 baseline:
  - `rigid_pyramids_8x6` (`f32`, `T=1/2/4/8`): `1.6960 / 1.0795 / 0.6906 / 0.6021 ms`, Hash `AACEA6C60A7E6FE5` (exact match)
  - `rigid_ragdolls_8x6` (`f32`, `T=1/2/4/8`): `0.1878 / 0.1408 / 0.1058 / 0.0870 ms`, Hash `85DEAD7BC2A5826A` (exact match)
  - `single_island_pile_simd` (`f32`, `T=1/2/4/8`): `19.8115 / 15.1237 / 11.1086 / 10.3974 ms`, Hash `D86883ED9F649E1C` (exact match)
  - `articulation_ragdolls_8` (`f32`, `T=1..8`): `0.6303 / 0.6305 / 0.6301 / 0.6297 / 0.6273 ms`, Hash `E4D9A598F1838A90` (exact match)
  - `marine_world` (`f32` / `f64`, `T=1..8`): `6.40–6.50 ms` (`ECA87CBE6C877963`) / `7.79–7.82 ms` (`1FD3216622BE4674`), `0.00` Allocs/step.

---

## 3. Cartograph Ledger

- Checked `.cartograph/departments/` (only `woodworking`) and `.cartograph/library/universal/` (47 widgets installed in `src/cg/`).
- Slice 55 is an internal `PhysicsWorld[T]` orchestration, barrier, and warm-start/statelessness refactor with no new standalone physics algorithm; no new Cartograph widget was extracted or modified.
- Gate 4 remains **47/47 = 100.0% live-imported, 0 deferred**, zero shadow copies.

---

## 4. Open Questions & Next Cycle

- Next cycle is **Cycle 220 (Slot 0 — Build Slice 56 Research, Even Creative Physics Exploration Track)**.
- Follow-on hardening candidate for a future odd slice: `world.nim` is now down to 6,646 LOC with a clean 3-kernel substep core; remaining modularity work could split subsystem coupling glue (fields/soft/fluid/fracture adapters) into dedicated internal include/module files while keeping zero overhead.
