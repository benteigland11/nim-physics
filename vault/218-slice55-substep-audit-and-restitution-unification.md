# Note 218 — Cycle 217 (Slot 1, Build Slice 55 Research Part B): All-Joint Warm-Leak Audit, Overflow-Color Restitution Verification & Eliminating `runColorPhaseParallel`

**Date:** 2026-12-26  
**Cycle:** 217 (Slot 1 — Odd Hardening, Usability, Performance & External Validation Track)  
**Target:** Build Slice 55  
**Prototype:** `vault/prototypes/cycle217_substep_audit_probe.nim` (live against `src/nim_physics`, `nim c -r -d:release --threads:on --mm:arc`)

---

## 1. Existing Test Sensitivity Audit (`enableWarmStarting = false`)

Grepped the entire repository (`src/` and `tests/`) for `enableWarmStarting`:
- Only **3 test files** touch `enableWarmStarting`:
  - `tests/test_slice8_parallel_and_stack_epa.nim:82` (`cfg.enableWarmStarting = true`),
  - `tests/test_slice25_aniso_porous_friction_heat.nim:393` (`cfg.enableWarmStarting = true`),
  - `tests/test_slice43_ccd_and_scaling.nim:56` (`cfg.enableWarmStarting = warm` across `warm in [true, false]` on sphere-vs-static-wall CCD — zero joints).
- `tests/test_slice53_snapshot_rollback.nim:439` tests binary serialization of the bool field only.
- **Conclusion:** Zero existing tests rely on the broken `enableWarmStarting = false` contact carryover (Bugs #1–#4) or stale joint impulse leak (Bug #5). Fixing Site 4 (`soColoredSimd` scalar fallback in `f64`) makes `test_slice43_ccd_and_scaling.nim` test genuine stateless per-substep contact solving in `f64` as well as `f32`.

---

## 2. All-6-Joint-Kind Warm-Leak Verification (`cycle217_substep_audit_probe.nim`)

Inspected `JointState[T]` (`src/nim_physics/dynamics/joints.nim:85–107`) and `solveOneJoint` (L595–1070) to confirm the exact set of per-substep warm-started impulse fields vs. frame-accumulated breakable-joint fields:
- **Must reset per substep when `not enableWarmStarting` (9 fields):**
  `distImpulse`, `linImpulse`, `angImpulse`, `angImpulse1`, `angImpulse2`, `motorImpulse`, `limitImpulse`, `swingLimitImpulse`, `twistLimitImpulse`.
- **Must NOT reset between substeps (4 frame-level fields):**
  `frameLinImpulse`, `frameAngImpulse` (zeroed once per frame in `prepareJoints` and summed across substeps by `accumulateOneJointSubstepImpulse` for substep-invariant break forces/torques), `lastForce`, `lastTorque`.

Live empirical probe (`cycle217_substep_audit_probe.nim`, 10 frames stepped with `enableWarmStarting = false`, then 1 frame compared against a freshly constructed world with identical body poses/velocities and zeroed joint impulses) proved **12 / 12 joint warm-leak failures** across all 6 joint types in both `float64` and `float32`:

| Joint Kind | `float64` `|dp|` (1 frame) | `float32` `|dp|` (1 frame) | Stale == Fresh? |
|---|---|---|---|
| `jkDistance` | `8.304323e-03 m` | `8.304239e-03 m` | `false` |
| `jkBallSocket` | `7.882259e-03 m` | `7.882309e-03 m` | `false` |
| `jkHinge` (motorized) | `7.942004e-03 m` | `7.941961e-03 m` | `false` |
| `jkWeld` | `1.292064e-02 m` | `1.292062e-02 m` | `false` |
| `jkPrismatic` (motor + limit) | `1.021012e-02 m` | `1.021015e-02 m` | `false` |
| `jkSwingTwist` (swing + twist + motor) | `7.888774e-03 m` | `7.888699e-03 m` | `false` |

All 6 joint types leak **7.9–12.9 mm of position error in a single 60 Hz frame** because `solveOneJoint` feeds persistent `j.*Impulse` into soft-constraint damping (`-soft.impulseCoeff * j.*Impulse`) and clamped motor/limit accumulators even when `enableWarmStarting = false`.

---

## 3. Overflow-Color + Restitution + `runColorPhaseParallel` Dead-Code Audit

### 3.1 Overflow-Color Stress Probe (`maxOv = 2`, `restitution = 0.45`)
Packed 24 dynamic spheres onto a central 4×4×4 m dynamic hub box (exceeding graph-coloring bucket capacity so `overflowColor` bucket has `maxOv = 2` contacts) and stepped 15 frames with `minIntraIslandContacts = 1` (forcing `substepTeamWorker` on `T=4`):
- **`warm = true`:** `S == T1 == T4` bit-exact across both `soColoredScalar` and `soColoredSimd` (`0x7549C1DC1B6D543F` `f64`, `0x9DBD027BA20E37C5` `f32`), confirming `overflowColor` + restitution + wide-4 SIMD match scalar bitwise.
- **`warm = false`:**
  - `f64` `soColoredScalar`: `S == T4 == 0x75FDB437DA739185`, `T1 == 0x580EA6A78362DA99` (Site 7b bug).
  - `f64` `soColoredSimd`: `S == T1 == 0x580EA6A78362DA99` (Site 4 + Site 7b both bugged), `T4 == 0x75FDB437DA739185`.
  - `f32` both orders: `S == T4 == 0x22921EF06ABD4E00`, `T1 == 0x3C9CBB9ECEA83FE3` (Site 7b bug).

Also verified `resetColorChunkWide4` (`src/nim_physics/dynamics/solver_simd.nim:249–254`) resets the exact same 3 impulse fields (`normalImpulse`, `tImpulse1`, `tImpulse2`) as `resetContactImpulsesOne` (`solver.nim:235–239`), and `narrowTaskWorker` (`world.nim:6408–6422`) already respects `enableWarmStarting` identically to serial narrowphase.

### 3.2 Eliminating Legacy `runColorPhaseParallel` (~200 LOC Removed!)
Auditing `runColorPhaseParallel` (`world.nim:3221–3355`) vs. `runSubstepColorPhase` (`world.nim:6436–6514`) uncovered a major dead-code / overhead simplification:
- `runColorPhaseParallel` (135 LOC) + `colorScalarWorker` (26 LOC) + `colorSimdWorker` (21 LOC) + `ColorScalarTaskCtx` + `ColorSimdTaskCtx` (**198 LOC total**) are unexported internal procs called at **only ONE line in the entire codebase**: `world.nim:6957` (`runColorPhaseParallel(w, soft, h, cpRestitution, pool, pCfg)`).
- Meanwhile, `runSubstepColorPhase` **already implements `cpRestitution`** (L6480–6485 for wide4 and L6509–6512 for scalar) — which was previously unreachable dead code!
- Moreover, `runColorPhaseParallel` dispatches up to `ov` separate `pool.parallelFor` wakeups (one per color bucket), whereas a 16-line `restitutionTeamWorker[T]` reusing `pool.parallelTeam` + `runSubstepColorPhase(..., cpRestitution, ...)` + `tid == 0` overflow loop executes restitution in a **single** team wakeup with zero per-color dispatch overhead.
- **API compatibility guard:** `ParallelWorldConfig.minColorBucketParallel*: int` is referenced by `benchmarks/bench_suite.nim:489` and `tests/test_simd_and_thin_shell_ccd.nim:159,202,483`, so keep the public field in `ParallelWorldConfig` (documented as retained for API compatibility) while deleting the 198 LOC of dead internal `runColorPhaseParallel` / `color*Worker` machinery.

---

## 4. Updated Net Refactoring Footprint for Slice 55

| Component | Before (LOC) | After (LOC) | Delta |
|---|---|---|---|
| `world.nim` `Color*TaskCtx`, `color*Worker`, `runColorPhaseParallel` -> `restitutionTeamWorker` | 198 | 16 | **-182 LOC** |
| `world.nim` 6 duplicated serial/fallback substep loops + duplicated narrowphase + duplicated island/color prep + 8-clause guard + 5 barriers -> unified helpers + `runSerialSubsteps` | ~430 | ~170 | **-260 LOC** |
| `joints.nim` `resetOneJointImpulses` + `resetJointImpulses` | 0 | 20 | **+20 LOC** |
| **Total net engine delta** | **8,198** | **~7,776** | **~-422 LOC** |

---

## 5. Cartograph Audit

- Re-verified `.cartograph/departments/` (only `woodworking`) and `.cartograph/library/universal/` (47 widgets, all 47 live-imported, Gate 4 = **47/47 = 100.0%, 0 deferred**).
- Slice 55 remains a pure internal orchestration/determinism refactor of `world.nim` and `joints.nim`; no new domain-independent widget extraction is warranted.

---

## 6. Next Steps (Cycle 218 — Slot 2 Pre-Flight Spec Freeze)

1. Freeze exact Nim proc signatures and module boundaries for `joints.nim` (`resetOneJointImpulses`, `resetJointImpulses`) and `world.nim` (`SerialContactMode`, `hasActivePreSolveFields`, `stepPreSolveFieldsSubstep`, `hasActivePostSolveSubsystems`, `stepPostSolveSubsystemsSubstep`, `canRunIslandParallel`, `runSerialNarrowphase`, `prepareIslandsAndColors`, `runSerialSubsteps`, `restitutionTeamWorker`, plus `substepTeamWorker` and `islandTaskWorker` fixes).
2. Freeze the complete 7-gate test specification for `tests/test_slice55_world_substep_unification.nim` (covering all 18 `f64`/`f32` × `warm` × `order` × `regime` determinism cells, all 6 joint types statelessness under `warm = false`, overflow-color + restitution parity, multi-field single-barrier `substepTeamWorker` parity, adversarial mass-ratio/substep/velocity-iteration sweeps, `ARC == ORC`, `0.00` allocs/step, and `nimble verify_pkg`).
3. Verify zero performance regression targets against existing `nimble bench` / `nimble bench_allocs` baselines.
