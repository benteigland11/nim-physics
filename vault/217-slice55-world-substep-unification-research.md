# Note 217 — Cycle 216 (Slot 0, Build Slice 55 Research): Unifying `world.nim` Substep Sites & Fixing `enableWarmStarting = false` Determinism & Joint Warm-Leak Bugs

**Date:** 2026-12-26  
**Cycle:** 216 (Slot 0 — Odd Hardening, Usability, Performance & External Validation Track)  
**Target:** Build Slice 55  
**Prototype:** `vault/prototypes/cycle216_world_unification_probe.nim` (live against `src/nim_physics`, `nim c -r -d:release --threads:on --mm:arc`)

---

## 1. Problem Statement & Motivation

`src/nim_physics/dynamics/world.nim` has grown to **7,042 LOC** and duplicates the `TGS_Soft` substep loop across **8 separate execution sites** (historically called the "7 substep sites", with `stepParallel`'s serial fallback split across `soCanonical` and colored paths):

| # | Site in `world.nim` | Lines | Trigger Condition | Warm-Start = `false` Contact Reset | Warm-Start = `false` Joint Reset |
|---|---|---|---|---|---|
| 1 | `step` — `soCanonical` | L6160–6198 | Serial `step()`, `soCanonical` | **Present** (`resetContactImpulses`) | **MISSING** |
| 2 | `step` — `soColoredScalar` | L6200–6239 | Serial `step()`, `soColoredScalar` | **Present** (`cpResetImpulses`) | **MISSING** |
| 3 | `step` — `soColoredSimd` wide4 | L6241–6283 | Serial `step()`, `soColoredSimd` + `useWide4Kernel(T)` (`f32` or `f64+AVX2`) | **Present** (`cpResetImpulses`) | **MISSING** |
| 4 | `step` — `soColoredSimd` scalar fallback | L6284–6322 | Serial `step()`, `soColoredSimd` + `not useWide4Kernel(T)` (`f64` default) | **MISSING (BUG #1)** | **MISSING** |
| 5 | `substepTeamWorker` | L6515–6598 | `stepParallel()`, colored, `threads > 1`, `contacts >= minIntraIslandContacts` | **Present** (`cpResetImpulses` + overflow) | **MISSING** |
| 6 | `islandTaskWorker` | L6599–6654 | `stepParallel()`, no coupled subsystems, `activeIslands >= minParallelIslands`, `threads > 1` | **MISSING (BUG #2)** | **MISSING** |
| 7a | `stepParallel` — `soCanonical` fallback | L6900–6932 | `stepParallel()`, `soCanonical`, not island-parallel | **MISSING (BUG #3)** | **MISSING** |
| 7b | `stepParallel` — colored serial fallback | L6959–7002 | `stepParallel()`, colored, `not canIntraPar` | **MISSING (BUG #4)** | **MISSING** |

In addition to these 8 substep bodies, `step` (L6073–6156) and `stepParallel` (L6694–6828) duplicate:
1. The serial narrowphase loop (L6080–6124 vs L6754–6795),
2. Joint preparation, cross-joint waking, island building, constraint coloring, and `deltaPos`/`deltaRotVec` zeroing (L6125–6156 vs L6797–6828),
3. The 5 pre-solve field subsystem hooks (`em`, `aero`, `vehicle`, `orbital`, `marine`) repeated 7 times (plus 5 separate barriers in `substepTeamWorker` L6536–6556 instead of 1 shared barrier),
4. The 3 post-solve coupled subsystem hooks (`articulations`, `cosseratRods`, `mpmSystems`) repeated 7 times,
5. The 8-clause `islandTaskWorker` exclusion guard (L6888), which every creative slice (Slices 44, 46, 48, 50, 52, 54) had to manually patch in 7–8 places.

---

## 2. Live Empirical Audit (`cycle216_world_unification_probe.nim`)

Running `vault/prototypes/cycle216_world_unification_probe.nim` across `warm in {true, false}`, `order in {soCanonical, soColoredScalar, soColoredSimd}`, `regime in {singleSmall, singleLarge, multiIsland}`, and `T in {float64, float32}` (20 steps at 60 Hz, `substeps = 4`, `velIters = 2`) measured:

### 2.1 Contact Determinism Matrix (`S == T1 == T4`)
- **`warm = true`:** **0 / 9 mismatches in `float64`** and **0 / 9 mismatches in `float32`** (including `soColoredSimd` + `multiIsland`, confirming `islandTaskWorker` scalar color-order contacts match `step` wide4 SIMD bitwise).
- **`warm = false` in `float64`:** **7 / 9 mismatches**:
  - `soCanonical` (`singleSmall`, `singleLarge`, `multiIsland`): `S` resets contacts (Site 1), `T1`/`T4` omit reset (Site 7a / Site 6) -> e.g. `singleSmall` `S=0xE7689AAB7DAB2E11` vs `T1=T4=0xEE854A0F014B5D6A`.
  - `soColoredScalar` (`singleSmall`, `singleLarge`, `multiIsland`): `S` resets contacts (Site 2), `T1` omits reset (Site 7b), `T4` resets in `singleLarge` (Site 5 `substepTeamWorker`, matching `S=0xD312B9D1C552822B` while `T1=0xE0F1D173BD960CD4` diverges!) and omits in `singleSmall`/`multiIsland` (Site 7b / Site 6).
  - `soColoredSimd` `singleLarge`: `S == T1 == 0xE0F1D173BD960CD4` (both bugged — Site 4 & Site 7b omit reset!) while `T4 == 0xD312B9D1C552822B` (Site 5 `substepTeamWorker` resets!).
  - **Cross-order serial divergence in `float64` (`warm = false`):** `soColoredScalar` (`0x7A8BB6FA18DA451B`) != `soColoredSimd` (`0x8C25EDAEC49F7CBD`) solely because Site 4 omits `cpResetImpulses`.
- **`warm = false` in `float32`:** **9 / 9 mismatches** (100% failure rate across all 3 orders × 3 regimes).

### 2.2 Newly Discovered Bug #5 — Stale Joint Impulse Leak when `enableWarmStarting = false`
Inspecting `src/nim_physics/dynamics/joints.nim` (L641, L655, L675, L690) revealed that `solveOneJoint` reads persistent per-substep impulses (`distImpulse`, `linImpulse`, `angImpulse`, `angImpulse1`, `angImpulse2`, `motorImpulse`, `limitImpulse`, `swingLimitImpulse`, `twistLimitImpulse`) for both soft-constraint impulse damping (`-soft.impulseCoeff * j.*Impulse`) and accumulated impulse clamping (`clamp(oldImp + dL, -maxImp, maxImp)`).
- When `enableWarmStarting = false`, **none of the 8 sites reset joint impulses**.
- Live test on a motorized hinge pendulum stepped 10 frames then compared for 1 frame against a freshly constructed world with identical body poses/velocities (zeroed joint impulses):
  - **`float64`:** `stale=0x65C30AE8D20F77CD` vs `fresh=0x3E5DC908411B9671`, `|dp| = 5.291442e-04 m`.
  - **`float32`:** `stale=0x8EAA8CC62848F276` vs `fresh=0x38ED9F6B81D39671`, `|dp| = 5.290444e-04 m`.
- Adding `resetOneJointImpulses` / `resetJointImpulses` in `joints.nim` and invoking it whenever `not enableWarmStarting` (across all 3 unified execution kernels, including `substepTeamWorker`'s `hasSerialTail` guard and `islandTaskWorker`'s per-island joint loop) makes `enableWarmStarting = false` genuinely stateless per substep for both contacts and joints.

### 2.3 Kinematic & Island-Parallel Safety Check (Verified Clean)
- Checked `integrateBodyForces` (L1525) and `integrateBodyPosition` (L1560): both early-return for `kind != btDynamic or isSleeping(i)`, confirming `islandTaskWorker` skipping non-`btDynamic` singleton islands does not drop kinematic integration.
- Checked `fractureSystem`: `stepBrittleFracture` runs in `finishStepPostSolve` (after the substep loop), so it remains compatible with `islandTaskWorker`.

---

## 3. Target Unified Architecture for Slice 55

Collapse the 8 duplicated substep bodies into **3 cleanly factored execution kernels** sharing **single-source-of-truth helpers**:

1. **Shared subsystem hooks (single source of truth in `world.nim`):**
   - `hasActivePreSolveFields(w)` & `stepPreSolveFieldsSubstep(w, h)` (`em`, `aero`, `vehicle`, `orbital`, `marine`).
   - `hasActivePostSolveSubsystems(w)` & `stepPostSolveSubsystemsSubstep(w, h, velIters)` (`articulations`, `cosseratRods`, `mpmSystems`).
   - `canRunIslandParallel(w)` = `not w.hasActivePreSolveFields() and not w.hasActivePostSolveSubsystems()`.
   - In `substepTeamWorker`, replace the 5 separate `if tid == 0: ...; bar[].wait(sense)` blocks with a single `if w[].hasActivePreSolveFields(): if tid == 0: w[].stepPreSolveFieldsSubstep(h); bar[].wait(sense)` — eliminating up to 4 redundant barriers per substep when multiple field systems are active.
2. **Shared narrowphase & constraint-graph prep helpers:**
   - `runSerialNarrowphase(w, dt)` — shared by `step` and `stepParallel`'s serial narrowphase fallback.
   - `prepareIslandsAndColors(w)` — shared by `step` and `stepParallel` (`prepareJoints`, cross-joint waking, `buildIslandsInto`, `islandId` assignment, `colorConstraintsInto`, `deltaPos`/`deltaRotVec` zeroing).
3. **Unified serial substep runner `runSerialSubsteps[T](w, substeps, velIters, h, soft)`:**
   - Replaces **6 of the 8 substep bodies** (Sites 1, 2, 3, 4, 7a, 7b) with ONE zero-alloc proc parameterized by `SerialContactMode = enum scmCanonical, scmColoredScalar, scmColoredSimd`.
   - Both `step` and `stepParallel`'s non-parallel fallbacks call `runSerialSubsteps`, making serial-vs-fallback drift structurally impossible.
4. **Fixed `substepTeamWorker` (Kernel 2) and `islandTaskWorker` (Kernel 3):**
   - `substepTeamWorker`: symmetric `if hasSerialTail:` in both `enableWarmStarting` and `else` branches (calls `resetJointImpulses`), and single pre-solve field barrier.
   - `islandTaskWorker`: adds `else:` branch calling `resetContactImpulsesOne` on `islandContacts[isl]` and `resetOneJointImpulses` on `islandJoints[isl]`.
5. **Joint impulse reset in `joints.nim`:**
   - `resetOneJointImpulses*[T: SomeFloat](j: var JointState[T]) {.inline.}`
   - `resetJointImpulses*[T: SomeFloat](joints: var openArray[JointState[T]]) {.inline.}`

---

## 4. Cartograph Audit

- **Departments (`.cartograph/departments/`):** Only `woodworking` exists; no physics/solver department.
- **Library (`.cartograph/library/universal/`):** 47 universal widgets present; `world.nim` and `dynamics/` already live-import `universal-fork-join-pool-nim`, `universal-graph-coloring-nim`, `universal-union-find-nim`, `universal-radix-sort64-nim`, `universal-gen-arena-nim`, `universal-fp-state-hash-nim`, and `universal-swing-twist3d-nim`.
- **Extraction assessment:** Slice 55 is an internal architectural hardening & bug-fix refactor of `PhysicsWorld[T]`'s step orchestration and `JointState[T]` reset logic, tightly coupled to `PhysicsWorld` internals. No new domain-independent widget is needed (Gate 4 remains **47/47 live = 100.0%, 0 deferred**).

---

## 5. Next Steps (Cycle 217 — Slot 1)

1. Verify whether any existing tests in `tests/` (especially `test_slice43_ccd_and_scaling.nim`) depend on the old `enableWarmStarting = false` behavior for joints or contacts, and check `nimble bench` / `nimble bench_allocs` overhead of the unified `runSerialSubsteps` dispatch (ensuring `0.00` allocs/step and zero regression on `1,000-box pile`, `ragdoll`, and `marine_world`).
2. Audit `runColorPhaseParallel` (L3221–3355) vs `runSubstepColorPhase` (L6436–6514) to see whether restitution or other color phases have any remaining duplication or edge-case mismatches (e.g., `overflowColor` handling when `enableWarmStarting = false` or `useWide4 = true`).
3. Prototype the unified `runSerialSubsteps` + `resetJointImpulses` + fixed `islandTaskWorker`/`substepTeamWorker` and verify **0 / 18 mismatches** across the full `f64`/`f32` × `warm` × `order` × `regime` matrix + **0.000e+00** joint warm-leak error.
