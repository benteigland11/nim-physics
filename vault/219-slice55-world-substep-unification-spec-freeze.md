# Note 219 — Cycle 218 (Slot 2, Build Slice 55 Pre-Flight Spec Freeze): `world.nim` 3-Kernel Substep Unification, `enableWarmStarting = false` Determinism & `restitutionTeamWorker`

**Date:** 2026-12-26  
**Cycle:** 218 (Slot 2 — Odd Hardening, Usability, Performance & External Validation Track)  
**Target:** Build Slice 55 (Cycle 219, Slot 3)  
**Prior Notes:** Note 217 (Cycle 216 — 8-site audit & Bugs #1–#5), Note 218 (Cycle 217 — all-6-joint warm-leak proof, overflow-color restitution audit & dead `runColorPhaseParallel` audit)

---

## 1. Frozen Module & API Specification

Slice 55 modifies **2 source files** (`src/nim_physics/dynamics/joints.nim`, `src/nim_physics/dynamics/world.nim`) and adds **1 comprehensive verification suite** (`tests/test_slice55_world_substep_unification.nim`). No public struct layouts or binary snapshot formats (`snapshot.nim`) change; `ParallelWorldConfig.minColorBucketParallel` is retained for source compatibility.

### 1.1 `src/nim_physics/dynamics/joints.nim` (+20 LOC)
Add two zero-allocation, generic `T: SomeFloat` procs directly after `warmStartJoints`:

```nim
proc resetOneJointImpulses*[T: SomeFloat](j: var JointState[T]) {.inline.} =
  ## Resets all 9 per-substep warm-started impulse accumulators so
  ## enableWarmStarting = false is genuinely stateless per substep.
  ## Preserves frameLinImpulse, frameAngImpulse, lastForce, lastTorque
  ## so breakable-joint thresholds remain substep-invariant.
  if not j.alive:
    return
  j.distImpulse = T(0)
  j.linImpulse = zeroVec3[T]()
  j.angImpulse = zeroVec3[T]()
  j.angImpulse1 = T(0)
  j.angImpulse2 = T(0)
  j.motorImpulse = T(0)
  j.limitImpulse = T(0)
  j.swingLimitImpulse = T(0)
  j.twistLimitImpulse = T(0)

proc resetJointImpulses*[T: SomeFloat](joints: var openArray[JointState[T]]) {.inline.} =
  for ji in 0 ..< joints.len:
    resetOneJointImpulses(joints[ji])
```

### 1.2 `src/nim_physics/dynamics/world.nim` (~-442 LOC net)

#### A. Delete Dead Internal `runColorPhaseParallel` Machinery (-198 LOC)
Remove unexported internal types & procs that had only a single call site (`world.nim:6957`):
- `ColorScalarTaskCtx[T]` (L3073–3080)
- `ColorSimdTaskCtx[T]` (L3081–3088)
- `colorScalarWorker[T]` (L3089–3113)
- `colorSimdWorker[T]` (L3114–3134)
- `runColorPhaseParallel[T]` (L3221–3355)

Retain `ParallelWorldConfig.minColorBucketParallel*: int` (referenced by `benchmarks/bench_suite.nim:489` and `tests/test_simd_and_thin_shell_ccd.nim:159,202,483`) with a doc comment noting it is kept for API compatibility.

#### B. Single-Source-of-Truth Subsystem & Prep Helpers
```nim
type
  SerialContactMode = enum
    scmCanonical
    scmColoredScalar
    scmColoredSimd

func resolveSerialContactMode[T: SomeFloat](order: SolveOrder): SerialContactMode {.inline.} =
  case order
  of soCanonical: scmCanonical
  of soColoredScalar: scmColoredScalar
  of soColoredSimd:
    if useWide4Kernel(T): scmColoredSimd else: scmColoredScalar

func hasActivePreSolveFields[T: SomeFloat](w: PhysicsWorld[T]): bool {.inline.} =
  w.emSystem.isActive() or w.aeroSystem.isActive() or w.vehicleSystem.isActive() or
    w.orbitalSystem.isActive() or w.marineSystem.isActive()

proc stepPreSolveFieldsSubstep[T: SomeFloat](w: var PhysicsWorld[T]; h: T) {.inline.} =
  if w.emSystem.isActive(): w.stepEmSubstep(h)
  if w.aeroSystem.isActive(): w.stepAeroSubstep(h)
  if w.vehicleSystem.isActive(): w.stepVehiclesSubstep(h)
  if w.orbitalSystem.isActive(): w.stepOrbitalSubstep(h)
  if w.marineSystem.isActive(): w.stepMarineSubstep(h)

func hasActivePostSolveSubsystems[T: SomeFloat](w: PhysicsWorld[T]): bool {.inline.} =
  w.articulations.len > 0 or w.cosseratRods.len > 0 or w.mpmSystems.len > 0

proc stepPostSolveSubsystemsSubstep[T: SomeFloat](
  w: var PhysicsWorld[T]; h: T; velIters: int;
) {.inline.} =
  if w.articulations.len > 0: w.stepArticulationsSubstep(h, velIters)
  if w.cosseratRods.len > 0: w.stepCosseratRodsSubstep(h)
  if w.mpmSystems.len > 0: w.stepMlsMpmSubstep(h)

func canRunIslandParallel[T: SomeFloat](w: PhysicsWorld[T]): bool {.inline.} =
  not w.hasActivePreSolveFields() and not w.hasActivePostSolveSubsystems()
```

Extract exact shared narrowphase & graph-prep helpers (verified character-for-character identical between `step` L6073–6156 and `stepParallel` L6754–6828):
- `proc runSerialNarrowphase[T: SomeFloat](w: var PhysicsWorld[T]; dt: T)`
- `proc prepareIslandsAndColors[T: SomeFloat](w: var PhysicsWorld[T])`
- `proc partitionIslandsForParallel[T: SomeFloat](w: var PhysicsWorld[T])` — called only when `w.canRunIslandParallel() and pool.threadCount() > 1`, skipping O(contacts + joints + islands) scratch partitioning whenever `T = 1` or any coupled subsystem is active.

#### C. The 3 Unified Execution Kernels + `restitutionTeamWorker`
1. **Kernel 1 — `runSerialSubsteps[T: SomeFloat](w: var PhysicsWorld[T]; mode: SerialContactMode; substeps, velIters: int; h: T; soft: SoftCoeffs[T])`:**
   Replaces Sites 1, 2, 3, 4, 7a, and 7b (all 6 serial/fallback substep loops in `step` and `stepParallel`):
   - Packs Wide-4 buckets once at entry if `mode == scmColoredSimd`.
   - Per substep `0 ..< substeps`:
     1. `for i in 0 ..< nBodies: integrateBodyForces(w, i, h)`
     2. `w.stepPreSolveFieldsSubstep(h)`
     3. If `w.cfg.enableWarmStarting`: warm-start contacts (by `mode`) + `warmStartJoints(w.arena, w.joints)`.
        Else: reset contact impulses (by `mode`) + `resetJointImpulses(w.joints)`.
     4. For `iter in 0 ..< velIters`: solve contacts with bias (by `mode`) + `solveJoints(w.arena, w.joints, h, true)`.
     5. `for i in 0 ..< nBodies: integrateBodyPosition(w, i, h)`
     6. If `w.cfg.enableRelaxation`: solve contacts without bias (by `mode`) + `solveJoints(w.arena, w.joints, h, false)`.
     7. `accumulateJointSubstepImpulses(w.arena, w.joints)`
     8. `w.stepPostSolveSubsystemsSubstep(h, velIters)`
   - Post-substep: apply restitution (by `mode`), then unpack Wide-4 buckets if `mode == scmColoredSimd`.

2. **Kernel 2 — `substepTeamWorker[T: SomeFloat]` + `restitutionTeamWorker[T: SomeFloat]`:**
   - Replace the 5 separate pre-solve field barrier blocks with a single barrier:
     ```nim
     if w[].hasActivePreSolveFields():
       if tid == 0:
         w[].stepPreSolveFieldsSubstep(h)
       bar[].wait(sense)
     ```
   - Under `else:` (`not enableWarmStarting`), change `if ovLen > 0:` to `if hasSerialTail:` so `tid == 0` resets BOTH overflow contacts AND `resetJointImpulses(w[].joints)` before `bar[].wait(sense)`.
   - Add 16-line `restitutionTeamWorker[T]` reusing `runSubstepColorPhase(..., cpRestitution, ...)` + `if ovLen > 0 and tid == 0` overflow restitution.
   - In `stepParallel`: call `barPtr[].reset()` before `pool.parallelTeam(substepTeamWorker[T], addr sCtx)` each substep, call `w.stepPostSolveSubsystemsSubstep(h, velIters)` after each substep, and call `barPtr[].reset()` immediately before `pool.parallelTeam(restitutionTeamWorker[T], addr sCtx)`.

3. **Kernel 3 — `islandTaskWorker[T: SomeFloat]`:**
   - Add `else:` branch to `if warmStart:` resetting both `islandContacts[isl]` (`resetContactImpulsesOne`) and `islandJoints[isl]` (`resetOneJointImpulses`).

---

## 2. Pre-Flight Integration Trap Audit (6 Traps Verified & Guarded)

| # | Trap | Root Cause | Frozen Fix |
|---|---|---|---|
| **T1** | `substepTeamWorker` skips joint reset when `ovLen == 0` | L6568 checked `if ovLen > 0:` instead of `if hasSerialTail:` | Gate `else:` tail on `if hasSerialTail:` and call `resetJointImpulses(w[].joints)` on `tid == 0` + `bar[].wait(sense)` |
| **T2** | `restitutionTeamWorker` `SenseBarrier` deadlock | `substepTeamWorker` takes an odd or even number of barrier waits depending on active subsystems/colors; entering `restitutionTeamWorker` with stale `barPtr[].sense == true` deadlocks | Call `barPtr[].reset()` immediately before `pool.parallelTeam(restitutionTeamWorker[T], addr sCtx)` |
| **T3** | Wide-4 double `pack`/`unpack` in `stepParallel` | `runSerialSubsteps` owns `pack`/`unpack` for `scmColoredSimd` | Only call `packColorBucketsWide4` / `unpackColorBucketsWide4` inside `if canIntraPar:` in `stepParallel`, never around the `else: w.runSerialSubsteps(...)` fallback |
| **T4** | Breakable-joint force/torque loss under `warm = false` | Clearing `frameLinImpulse` / `frameAngImpulse` per substep would drop all but the last substep's impulse | `resetOneJointImpulses` clears only the 9 per-substep fields; preserves `frameLinImpulse`, `frameAngImpulse`, `lastForce`, `lastTorque` |
| **T5** | Breaking `benchmarks/bench_suite.nim` or `tests/test_simd_and_thin_shell_ccd.nim` | External callers initialize `ParallelWorldConfig.minColorBucketParallel` | Keep `minColorBucketParallel*: int` on `ParallelWorldConfig` while deleting the 198 LOC of dead internal `runColorPhaseParallel` / `color*Worker` code |
| **T6** | `islandTaskWorker` contact order parity | `stepParallel` builds `islandContacts[isl]` in canonical order for `soCanonical` and color order for `soColored*` (verified L6845–6859) | Adding the `else:` reset branch in `islandTaskWorker` achieves exact bitwise parity across all 3 `solveOrder` modes and both `warm` settings |

---

## 3. Baseline Performance & Zero-Allocation Guardrails

Live `nimble bench_allocs` baseline captured on Cycle 218 (`-d:release -d:nimAllocStats --mm:arc`, 0.00 Allocs/step across all 63 rows):
- `rigid_pyramids_8x6` (`f32`, `T=1/2/4/8`): `1.70 / 1.06 / 0.74 / 0.62 ms`, Hash `AACEA6C60A7E6FE5`
- `rigid_ragdolls_8x6` (`f32`, `T=1/2/4/8`): `0.20 / 0.16 / 0.10 / 0.10 ms`, Hash `85DEAD7BC2A5826A`
- `single_island_pile_simd` (`f32`, `T=1/2/4/8`): `20.54 / 15.30 / 11.67 / 9.77 ms`, Hash `D86883ED9F649E1C`
- `articulation_ragdolls_8` (`f32`, `T=1/2/4/8`): `0.63 / 0.64 / 0.64 / 0.63 ms`, Hash `E4D9A598F1838A90`
- `marine_world` (`f32` / `f64`): must remain `0.00` Allocs/step with identical hashes.

**Hard Acceptance Bar for Slice 55:**
- All `enableWarmStarting = true` benchmark hashes MUST remain **100% bit-exact**.
- All `nimble bench_allocs` rows MUST remain **`0.00` Allocs/step**.
- No median timing regression beyond run-to-run noise; `single_island_pile_simd` (4/8T) and multi-field `substepTeamWorker` scenes should match or improve thanks to single-wakeup `restitutionTeamWorker` and single-barrier pre-solve fields.

---

## 4. Frozen 7-Gate Verification Plan (`tests/test_slice55_world_substep_unification.nim`)

| Gate | Name | Verification Scope (both `float64` & `float32`, end-to-end `step()` & `stepParallel()`) |
|---|---|---|
| **S55-1** | **36-Cell Determinism Matrix** | `f64`/`f32` × `warm in [true, false]` × `order in [soCanonical, soColoredScalar, soColoredSimd]` × `regime in [singleSmall, singleLarge, multiIsland]`: assert `S == T1 == T4 == T8` bit-exact (`0/36` mismatches) AND `f64` `soColoredScalar == soColoredSimd` when `not useWide4Kernel(float64)`. |
| **S55-2** | **All-6-Joint Statelessness (`warm = false`)** | All 6 `JointKind`s (`jkDistance`, `jkBallSocket`, `jkHinge` motorized, `jkWeld`, `jkPrismatic` motor+limit, `jkSwingTwist` swing+twist+motor) stepped 10 frames then compared 1 frame against a freshly constructed world with identical body poses/velocities: assert **bit-exact** `staleHash == freshHash` (`|dp| == 0.0`) in `f64` & `f32`, across `step()`, `substepTeamWorker`, and `islandTaskWorker`. |
| **S55-3** | **Breakable-Joint Frame Impulse Preservation** | Verify `frameLinImpulse`, `frameAngImpulse`, `lastForce`, `lastTorque`, and break thresholds remain substep-invariant (`substeps = 4`) under `enableWarmStarting = false`, proving Trap T4 is preserved. |
| **S55-4** | **Overflow-Color + `restitutionTeamWorker` Parity** | 24 dynamic spheres packed onto a 4×4×4 m dynamic hub box (`overflowColor` `maxOv >= 2`, `restitution = 0.45`, `minIntraIslandContacts = 1`, `warm in [true, false]`): assert `S == T1 == T4 == T8` bit-exact across `soColoredScalar` & `soColoredSimd` with zero barrier deadlocks across odd & even substep/iteration counts. |
| **S55-5** | **Multi-Field Single-Barrier & Coupled Subsystem Parity** | Multi-subsystem world exercising `em + aero + marine` (pre-solve fields) + `articulations` (post-solve) with `warm in [true, false]` and `minIntraIslandContacts = 1`: assert `S == T1 == T4 == T8` bit-exact and zero `islandTaskWorker` bypass. |
| **S55-6** | **Adversarial Parameter Sweep** | Sweep mass ratios `[1:1, 10:1, 100:1]`, `substeps in [1, 4, 8]`, `velocityIterations in [1, 4, 8]`, `enableRelaxation in [true, false]`, and `warm in [true, false]`: assert finite states, bounded penetration/drift, and `S == T4` bitwise parity across every sweep point. |
| **S55-7** | **`ARC == ORC`, `0.00` Allocs & Packaging Gate** | Verify `--mm:arc == --mm:orc` bitwise hashes, `(allocCount: 0, deallocCount: 0)` steady-state heap allocations under `-d:nimAllocStats`, `nimble test` (56/56 suites), `nimble examples` (13/13), `nimble bench_allocs` (`0.00` all rows), and `nimble verify_pkg` (3/3 modes). |

---

## 5. Cartograph Ledger

- Checked `.cartograph/departments/` (only `woodworking`) and `.cartograph/library/universal/` (**47** widgets, **47/47 = 100.0% live-imported, 0 deferred**).
- Slice 55 is a pure internal orchestration/determinism refactor of `world.nim` and `joints.nim`; Gate 4 remains **47/47 = 100.0% live, 0 deferred** with zero shadow copies introduced.
