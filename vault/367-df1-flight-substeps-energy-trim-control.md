# 367 — DF-1 research: flight substep integration, energy ledger, trim, and control

**Cycle 357 (Slot 1), Jan 1, 2027.** Research only; no engine code changed.
**Focused question:** At which exact phases must DF-1 read and change the aircraft state so that serial and parallel stepping, persistence, and energy bookkeeping are correct?

Labels follow note 366: **[V]** checked against source this cycle; **[C]** computed this cycle in scratch code; **[P]** proposed design or tolerance; **[U]** unverified. Source line numbers refer to commit `592a6c7`. Scratch files: `/workspace/df1-cycle357/` (outside the repo). The Nim probe is in a detached scratch worktree there.

## 1. Summary

1. Adding a call to `stepPreSolveFieldsSubstep` is **not sufficient**. The parallel thread team also gates that call on `hasActivePreSolveFields`, and the island-parallel kernel has no pre-solve call at all.
2. `buildCompoundShape` derives inertia from collider geometry. Build the compound from the aircraft's own inertia and rotate its children into that principal frame.
3. Energy must be recorded at the beginning of each substep, around flight impulses, at the end of each substep, and after restitution/CCD. Separate exact discrete bookkeeping from continuous physical work.
4. **Correction to note 366:** the cycle-356 scratch model had a wrong above-military thrust formula. With the published formula, the 850 ft/s, 3,000 ft, 6 g turn needs throttle 0.795 (not 0.925), and the 900 ft/s sea-level 9 g turn is thrust-feasible at throttle 0.924.
5. OQ-DF-15: TP-1538 itself can be digitized freely in the US. DAVE-ML is not automatically public domain. Recommend embedding only independently written equations and numerical values with attribution, and decide at cycle 358.

## 2. Data provenance and licensing (OQ-DF-15)

| Material | What was verified | Recommendation |
|---|---|---|
| NASA TP-1538 [L1] | A NASA Langley technical paper; the last report page reads "Unclassified - Unlimited". US copyright is unavailable for US government works [L2]. NASA says such works may generally be used without permission [L3]. | **Use and redistribute** mass properties and any tables digitized directly from it, with NASA attribution. This is the cleanest route for DF-2 high-α data. |
| NASA/TM-2003-212145 [L4] | Distribution statement "Unclassified-Unlimited". It describes reduced simulations; its appendix lists the F-16 MATLAB files separately. The report itself does not print all F-16 coefficient tables. | Use for equations and trim method. Unclassified-unlimited is a distribution marking, not by itself a license to third-party code. |
| Caltech Fortran [L5] | The current page cites NASA TP-1538 only. No license found on the page or in the saved file. Public availability does not grant a license explicitly. | Do not copy Fortran code. |
| NASA DAVE-ML F-16 file [L6] | Header author is NASA Langley, but the description says it was obtained from E. A. Morelli's MATLAB scripts and is based on his adaptation of Stevens and Lewis. An embedded script comment says "Copyright (C) 2000 Eugene A. Morelli". NASA states that its use of third-party copyrighted material does not convey rights to others [L3], [L7]. | Treat as mixed provenance, **not** as an unqualified NASA public-domain product. |
| nasa/DAVEtools [L8] | Distributed under NASA Open Source Agreement 1.3, written for the DAVEtools software (LAR-17460-1). | Its license covers that software; it is not evidence of a separate grant for the F-16 data file. No DAVEtools code is needed. |

Facts themselves are not copyrightable, but an original selection or arrangement can be; 17 U.S.C. §103 protects only the added material of a compilation [L9], [L10]. The reduced grid may reflect a choice of selection. Whether copying the whole reduced table set is permissible is therefore a legal judgment that this research cannot settle.

**Recommendation for cycle 358 [P]:**
- Continue with the reduced model for DF-1, writing original Nim code and storing only numerical values, converted into our own layout. Keep the provenance record and add a third-party attribution file naming NASA TP-1538, Garza & Morelli, Stevens & Lewis, Caltech, Morelli, and DAVE-ML. Do not mark those values as originally MIT-authored data, and do not copy source scripts or comments.
- Do not assume the MIT ports in note 366 remove this issue: note 366 found only their repository-level licenses, and a port cannot necessarily relicense upstream data. F16Dynamics also has transcription errors.
- If a fully unencumbered data set is required, derive a reduced set directly from TP-1538 and validate it again; do not expect it to reproduce the reduced-model trim gates exactly.
- Outside the US, copyright treatment differs and was not researched [U]. This is an engineering assessment, not legal advice.

Add `license*: string` and `attribution*: string` to `DataProvenance`.

## 3. Exact engine phases [V: repository source]

Public `step` and `stepParallel` (world.nim 8254, 8259) call `guardedWorldStep`, then `stepUnchecked` or `stepParallelUnchecked`.

### 3.1 One outer step

1. A finite `dt ≤ 0` returns without advancing. Non-finite dt is rejected by numerical preflight (8155–8169).
2. Thermal pre-step and tendon frame begin. `h = dt / max(1, cfg.substeps)`. Broadphase and narrowphase run once using the committed poses.
3. `prepareIslandsAndColors` zeros `deltaPos` and `deltaRotVec` (7388–7430).
4. Each substep (serial `runSerialSubsteps`, 7508–7562):
   1. `beginFlexSubstep`.
   2. `integrateBodyForces` for every body (1827): combines gravity × `gravityScale` and accumulated force into one linear impulse; applies accumulated torque using cached `invInertiaWorld`; then applies the gyroscopic update; then implicit damping.
   3. `stepPreSolveFieldsSubstep` (7008): EM → aero → vehicles → tracked → orbital → marine → variable mass → Eulerian buoyancy.
   4. Tendon and hydraulic preparation, warm starting or reset, contact/joint/hydraulic velocity iterations.
   5. `integrateBodyPosition` (1862): adds `linVel*h` to `deltaPos` and `angVel*h` to `deltaRotVec`.
   6. Relaxation contacts and joints, then accumulated impulses.
   7. `stepPostSolveSubsystemsSubstep` (7323).
5. After all substeps: hydro finish and restitution, still using displacement deltas.
6. `finishStepPostSolve` (3343): finish flex, CCD, commit pose and refresh cached world inertia, **clear force and torque accumulators**, contact events, sleeping, fracture, thermal pass.

### 3.2 Force and impulse APIs

| API | Behavior | Consequence for flight |
|---|---|---|
| `applyForce` (741), `applyTorque` (1047) | Add to world-frame accumulators and wake the body. Accumulators persist across every substep and are cleared only at the end of the outer step. | A constant user force applied here produces the same total impulse for any substep count. The comment in `stepAeroSubstep` about "substep scaling" should not be read as saying a constant accumulator force is scaled incorrectly. Still, flight must not write these accumulators: it would mix with user forces and torque would use cached inertia. |
| `applyImpulse` at CG (771) | Immediate linear velocity change. | Valid for central thrust and aerodynamic force. |
| `applyImpulse` at a point (750), `applyAngularImpulse` (1056) | Use cached `sims[i].invInertiaWorld`, which is refreshed at frame end. `applyImpulse` at a point also uses committed `sims[i].pos`. | Do not use for flight torques inside later substeps. |
| Aero subsystem (5163–5178) | Writes velocity directly and uses `emLivePose` (4681) and `emLiveInvInertiaWorld` (4691). | Copy this pattern through an internal flight helper. |

### 3.3 Parallel paths

- **Kernel 1**, serial: `runSerialSubsteps`, also the fallback for `stepParallel`.
- **Kernel 2**, intra-island team: thread 0 runs `stepPreSolveFieldsSubstep` only if `hasActivePreSolveFields()` (7835–7838). The predicate (6996) lists existing subsystems explicitly.
- **Kernel 3**, island parallel: `islandTaskWorker` never calls the pre-solve or post-solve subsystem hooks. `canRunIslandParallel` (7338) disables it when either pre-solve or post-solve subsystems are active.
- Default parallel thresholds: 128 contacts for the team path, 2 islands for island-parallel (268–275). A two-aircraft airborne test through `stepParallel` can silently run the serial fallback. My parallel probe run matched serial but probably took that fallback; it is not evidence for the threaded paths [C].
- Therefore add flight to **both** `hasActivePreSolveFields` and `stepPreSolveFieldsSubstep`. Add any beginning-of-substep flight hook to both Kernel 1 and Kernel 2 (thread 0 with a barrier). Post-solve is already shared by both kernels (7562, 8143).

### 3.4 Gyroscopic integration

`integrateBodyForces` applies gyro motion **before** flight impulses. Default `gmImplicitEuler` calls `gyroImplicitEulerBody(wBody, iBody, h, 1)`; `gmSplitting` uses `freeRigidSplitStep` and keeps only the resulting angular velocity; `gmNone` skips it. Both gyro modes require positive diagonal inertia on all axes. The equation is `I ω̇ = M − ω × (I ω)` (`cg/universal_rigid_rotation_nim/src/rigid_rotation_lib.nim` 114). Flight adds only `−ω × H_engine`, the engine momentum being fixed along aerodynamic forward axis. Freeze DF-1 to `gmImplicitEuler` [P], since that is the tested default; reject `gmNone`.

## 4. Principal axes and collider

Define C as the map from aerospace coordinates to engine-local coordinates: `C (x, y, z) = (x, −z, y)`. Let `q_AP` rotate vectors from principal coordinates into engine-local aerodynamic coordinates.

- Physics orientation: `q_WP = q_WA * q_AP`.
- Recover aerodynamic orientation: `q_WA = q_WP * conj(q_AP)`.
- Convert a world vector to aerospace: `C⁻¹ rotate(conj(q_WA), v)`.
- The body origin must be the aircraft CG.

Analytical F-16 check [C]: aerospace tensor `[[Ix,0,−Ixz],[0,Iy,0],[−Ixz,0,Iz]]`. Let `θ = ½ atan2(2 Ixz, Iz − Ix) = 1.04916°`. The principal frame is rotated by **−θ about the aerospace y axis**, which is the same angle about engine-local z. The opposite sign increases the off-diagonal term. Verify principal inertia from any eigensolver by reconstructing the tensor.

Compound recipe [P, exercised C]:
1. Call `buildCompoundShape(children, recenterToCom=false)`, with children authored in engine-local aerodynamic coordinates about the CG.
2. Replace `built.massProps` with aircraft mass, zero COM, full inertia in engine-local aerodynamic axes, principal inertia, and `principalRot = q_AP`.
3. For every child, set `localXf = inverse(transform(q_AP, 0)) * localXf` and refresh `localAabb`; refresh `localBounds`; set `recentered=true`.
4. Call `createCompoundBody` with the aerodynamic authoring pose, zero damping, and `ccdEnabled=true`.

Add a small explicit-mass builder in `src/nim_physics/collision/compound.nim` to encapsulate steps 1–3 [P]. CCD already handles compound children (world.nim 2674–2685). Avoid changing mass properties during a substep: `setBodyMassProperties` refreshes inertia from the **committed** rotation (arena.nim 169–190). Defer optional fuel updates to outer-frame boundaries. DF-1 baseline remains constant mass.

## 5. Proposed flight subsystem and energy ledger [P]

Define `FlightSystem[T]` in a standalone module imported before `PhysicsWorld`, and include `dynamics/world_flight.nim` near the existing includes (7306–7316). `destroyBody` occurs much earlier, so forward-declare its flight hook as for flex (284–286). Keep a stable slot order and resolve dense indices from generational handles every substep; arena deletion swaps bodies.

**Beginning of each substep — add `beginFlightSubstep(h)`:** wake any sleeping aircraft **before** gravity is applied, check conflicting attachments, and capture initial position, orientation, and velocities. If the aircraft is woken only in the pre-solve hook, that substep has already skipped gravity and gyro motion. Run schedules and the 60 Hz controller here. `PhysicsWorld` has no global simulation clock; keep a float64 clock in `FlightSystem`.

Put flight **first** in `stepPreSolveFieldsSubstep`, before the existing subsystems. Then the change between the captured initial state and the flight hook consists only of `integrateBodyForces`.

Let E_k = ½m|v|² + ½ω_p·I_pω_p, U = −m g·x.

1. **Base integration:** from the captured initial state to the state entering flight. Split linear gravity and external-force work analytically in a fixed attribution order, gravity first and then user force, although the engine applies their sum. Assign any user torque its own angular work; the remaining base kinetic change is gyro/damping.
2. **Evaluate all flight loads once** from the live pose and the velocity entering the flight hook. Air-relative velocity is `v − wind`.
3. **Apply in fixed order:** thrust, aerodynamic force, aerodynamic moment, engine-momentum moment. Use live inverse inertia for angular impulses:
   - `ΔK_lin = (v₁ − v₀) · m (v₁ + v₀)/2`
   - `ΔK_rot = (ω₁ − ω₀) · I (ω₁ + ω₀)/2`, in principal coordinates.
   Evaluate in float64 from actual before/after velocities. This includes rounding of the stored velocity and avoids subtracting two large energies.
4. **Physical work:** accumulate `h F·v` and `h M·ω` from the same entry state, using **ground-frame** velocities. Also store the sum of absolute increments.
5. **End of substep:** at the end of `stepPostSolveSubsystemsSubstep`, record the kinetic change since the flight impulses as `otherAndContact`, and record potential change `−m g·(x₁−x₀)`. Call this channel contact work only in scenes without other subsystems acting on the aircraft.
6. **End of outer step:** capture kinetic energy immediately after each substep kernel returns, before restitution. Close the interval at the beginning of the pose-commit loop in `finishStepPostSolve`, after CCD, and add the change to `otherAndContact`.
7. **Keep aircraft awake:** prevent any island containing an aircraft from sleeping in section 7 of `finishStepPostSolve`, following flex and tendons (3437–3445).

Two closure measures:
- **Discrete closure:** `ΔE − (thrust + aero + aero moment + engine moment + gravity kinetic + potential + gyro/base remainder + otherAndContact)`. This tests bookkeeping.
- **Physical closure:** `ΔE − (physical thrust + physical aero + physical aero moment + physical engine moment + contacts)`. This includes integration error and is the note 366 viability metric. Do not include gyro or gravity integration error in this subtraction, or it hides the error.

In wind, ground-frame aerodynamic work can be positive because moving air transfers energy; do not force it to be negative.

### 5.1 Patched-engine probe [C]

The scratch copy added a flight hook to the real `PhysicsWorld.step`. It used the reduced F-16 aerodynamic tables, fixed trim elevator, and **fixed trim thrust**, legacy atmosphere, legacy gravity. Start: 600 ft/s at 15,000 ft, x_cg 0.30. Duration 10 s, outer rate 60 Hz. This is not the 180 s controlled scene.

The two-child compound's world-space test points matched the authored aerodynamic frame within 9.1×10⁻¹³ m (f64) and 4.9×10⁻⁴ m (f32). Inertia derived from those collider boxes was (158885, 145952, 17943) kg·m², clearly different from the F-16 inertia.

| f64 substeps | Final altitude error (m) | Max speed error (m/s) | ΔE (J) | Physical work (J) | \|ΔE − physical work\| / Σ\|W\| |
|---:|---:|---:|---:|---:|---:|
| 1 | 0.4633 | 0.0577 | 140466 | −8753 | 0.424% |
| 2 | 0.2316 | 0.0289 | 70208 | −4357 | 0.212% |
| 4 | 0.1158 | 0.0144 | 35098 | −2174 | 0.106% |
| 8 | 0.0579 | 0.0072 | 17547 | −1086 | 0.053% |
| 16 | 0.0289 | 0.0036 | 8773 | −543 | 0.026% |

All errors halve when the substep halves: first-order convergence. Discrete kinetic bookkeeping left a residual below 10⁻⁷ J in these f64 runs.

- Thrust and aerodynamic work were each about 17.6 MJ and nearly canceled. The denominator therefore makes a 37.3 kJ residual at 4 substeps look like 0.106%. **Report absolute residuals as well.**
- At 4 substeps, gravity kinetic work plus potential change was +18,636 J, half of the total residual. Gravity is applied before flight forces, while position uses the velocity after all forces. This is expected first-order error.
- f32 at 4 substeps: altitude error 0.0225 m, energy residual 3,141 J. The reported maximum speed change was exactly zero: small horizontal velocity increments were lost at f32 precision near 183 m/s. The default gates still passed. Use float64 for ledgers and time, and report f32 speed drift over the full scene.
- Cached angular impulses differed only slightly in nearly level flight; the principal-axis correctness argument still requires live inertia.
- Torque-free rotation, initial aerospace rates (1.2, 0.5, 0.4) rad/s, 2 s, initial kinetic energy 24,934 J: default gyro integration lost 565.6 J, 143.3 J, and 36.0 J at 1, 4, and 16 substeps. Continuous torque-free rotation does no work. Record this as numerical gyro error.
- When absolute work is zero, a ratio is undefined. My scratch output printed zero for that case; the engine must instead return zero only if the residual is also zero, and otherwise report an absolute error or use a documented floor.

## 6. Hashing, snapshots, faults, and lifecycle [V]

| Concern | Existing location | Required flight change [P] |
|---|---|---|
| Hash | `worldStateHash`, world.nim 8277 | Append flight hash only when flight records exist, preserving hashes of worlds without aircraft. Hash every field that affects continuation. |
| Snapshot registration | `SnapshotSubsystem`, snapshot.nim 141–165; last is `ssFlex`, bit 22 | Append `ssFlight` bit 23, tag `FLGT`. The mask is uint32 and derived automatically, but old readers will reject unknown bits. |
| Snapshot chunks | `tagRank` 1707–1741; `NumChunkRanks=32` (293); rank = 9 + subsystem bit | Add rank 32 and raise `NumChunkRanks` to 33. |
| Snapshot encode/decode | `coveredSubsystems` 585; encode 951–973; decode 3650–3784 | Encode and decode optional chunk; validate handles, indices, enums, counts, and finite values before committing. Follow `snapshot_flex.nim`. |
| Restore | flex at 3998 | Clear flight state when a full snapshot has no flight chunk. Keep existing legacy-partial behavior. |
| Unsupported save | `encodeWorld` 1636; `activeOptionalSubsystems` 570 and `hasActiveOptionalSubsystem` | If DF-1 ships before flight snapshots, update **both** predicates so saving fails with `seUnsupportedActiveSubsystem`. |
| Numerical scan | `scanWorld`, world_numerical.nim 147–496 | Append `nsFlight` to `NumericalSubsystem` without renumbering existing values; scan flight state before and after steps. Include ledger values. |
| Destruction | `destroyBody`, world.nim 685–722 | Deactivate the flight record before destroying the body. Fracture and free-surface code also call this wrapper. |

Snapshots must include: flight clock and controller tick; aircraft-set data or a verified dataset identifier plus digest; principal rotation; generational handles and slot generations; engine power, surfaces, held controller outputs, integrators, mode, commands, schedule cursor, wind, atmosphere settings, flags, fuel, ledger, and initial ledger energy. Embedding dataset values makes a snapshot self-contained; if only an identifier is stored, reject a digest mismatch. DF-1 wind should be a stored constant vector or a named registered wind. Do not store anonymous closures.

**Rollback correction:** default `step` and `tryStep` do **not** restore the world after a numerical fault. They latch the fault (`guardedWorldStep`, 8210–8238). Only opt-in `tryStepRollback` and `tryStepParallelRollback` (snapshot.nim 4235–4265) save a strict checkpoint and restore it. Note 366's statement that invalid inputs "roll back" should be read accordingly. Flight may report strict-envelope failure through a dedicated fault diagnostic collected by `collectStepFault`.

Additional checks:
- `AeroSystem` attachments are added directly through `fields/aerodynamics.nim` (116, 172, 201), so rejecting a conflict only in `addAircraft` is insufficient. Check existing attachments at creation and recheck live attachments at the start of each outer step; likewise reject aircraft conflicts with variable-mass or other overlapping propulsion by default.
- Recheck gyro mode, damping, gravity direction, and dynamic body type before stepping, because public configuration can change later. Raise a fault rather than silently changing the user's settings.
- External teleports and velocity setters change energy. Record external edits as a separate ledger channel, or mark the ledger as externally disturbed; `setBodyLinVel` and `setBodyAngVel` are at world.nim 1006 and 1019.
- `removeAircraft` detaches flight behavior; destroying the body also removes the aircraft record. Stale generational IDs fail. Keep tombstones or reuse slots with incremented generations.

## 7. Engine correction

Caltech `ENGINE_THRUST` [L5] and NASA/TM-2003-212145 [L4] both give, for power P ≥ 50:
`T = T_mil + (T_max − T_mil)(P − 50)/50`.
For P < 50: `T = T_idle + (T_mil − T_idle) P/50`.

The previous scratch file `/workspace/df1-cycle356/ref.py` used a different expression for P ≥ 50, causing a discontinuity at 50. Below-military results in note 366 are unaffected; its 6 g and 9 g throttle results are not. The current scratch code replaces that function only in its own process.

| Turn, legacy atmosphere, x_cg 0.30 | Required thrust (lbf) | Note 366 throttle | Corrected throttle [C] |
|---|---:|---:|---:|
| 6 g, 850 ft/s, 3,000 ft | 13078.5 | 0.925 | **0.7946** |
| 9 g, 900 ft/s, sea level | 21619.8 | 2.043, infeasible | **0.9243, feasible in this model** |

At 900 ft/s sea level, corrected maximum thrust is 26,154 lbf. This is a result of the reduced model only; it does not establish a structural or real-aircraft capability at 9 g. Use a high-altitude case for the infeasible gate: **4 g, 700 ft/s, 30,000 ft** requires 17,154.3 lbf and returns thrust-infeasible [C].

## 8. Trim solver [P, tested C]

NASA/TM-2003-212145 solves trim by Newton–Raphson with central differences, bypassing engine lag so actual power equals commanded power (printed p. 10) [L4]. Proposed DF-1 solver always iterates in float64, offline.

1. Validate finite inputs, V > 0, n ≥ 1, mass > 0, and altitude. Use the selected atmosphere and gravity.
2. Level flight unknowns: `[α, δe, thrust]`. Turns: add `[β, δa, δr]`. Fix bank to `d arccos(1/n)`, d = +1 right, −1 left, and turn rate `Ω = d g sqrt(n²−1)/V`.
3. Construct pitch for zero climb:
   `θ = atan2(sin φ sin β + cos φ sin α cos β, cos α cos β)`.
   Body rates: `(p,q,r) = (−Ω sin θ, Ω cos θ sin φ, Ω cos θ cos φ)`.
4. Residual: body acceleration `F/m + gravity − ω × v`, divided by g, and angular acceleration `I⁻¹(M − ω × (Iω + H_engine))` divided by 1 rad/s². Level uses forward and vertical acceleration plus pitch acceleration. These residuals avoid dividing by airspeed.
5. Scale each unknown: α 0.05 rad, elevator 5°, thrust 5,000 lbf (convert to SI in Nim), β 0.02 rad, aileron and rudder 5°. Central differences use 0.001 of each scale, one-sided at bounds.
6. Solve the small dense Jacobian with partial pivoting. Limit each scaled Newton component to 3 by scaling the whole step. Project onto bounds: α −10…45°, β ±30°, elevator ±24°, aileron ±21.5°, rudder ±30°. Leave thrust broadly bounded only for diagnosis.
7. Backtracking: up to 12 halvings, accept if half squared residual decreases sufficiently. Maximum 40 iterations per start.
8. Deterministic starts: α = 3°, 12°, 25°, −3°, 36°, with elevator −2°, thrust 2,200 lbf × n, lateral unknowns zero. Stop at the first converged start.
9. After convergence, invert the engine table at the actual altitude and Mach. If required thrust is below idle or above maximum, return `infeasible` with reason and required thrust. If no residual converges, return `noConvergence`; a bounded failure is not proof of physical infeasibility. Reject `initFromTrim` unless status is `ok`.
10. **Gate:** recompute all residuals using the returned throttle, power, and surfaces, in both float64 and the target T. Require max normalized residual ≤ 1e-4 f64 and ≤ 1e-3 f32 as in note 366, and verify steady engine power. The internal stopping target is 1e-8, accepting up to 1e-6 before trying another start.

Scratch results [C]: Concordia, both Farré cases, 85 m/s at 300 m, CG 0.35 and 0.38, and right/left turns all reproduced the expected values or symmetric solutions. Most cases needed 2–3 iterations; Farré at 35° needed 7. All accepted residuals were below 1e-9. An attempted 40 ft/s trim returned `noConvergence`.

## 9. Minimal 60 Hz controller [P, tested C]

Cascaded loops are standard for altitude and attitude autopilots [L11], [L12]. All gains below are proposed, tuned values, not published F-16 flight-control laws.

**Clock:** keep controller tick, next tick time, previous update time, and held outputs. At the beginning of a substep, apply due schedule entries, then update if the flight time has reached the next tick. The first substep updates immediately. Advance the next tick by 1/60 s; if a substep is longer than 1/60 s, update only once, skip missed ticks, and use elapsed time for integration. Hold commands between updates. This makes controller timing deterministic, but tick placement differs slightly when substeps do not divide 1/60 s exactly.

Each tick, with dynamic-pressure gain `s = clamp(300 lbf/ft² / q̄, 0.45, 3)` (300 lbf/ft² = 14,364 Pa):

1. **Altitude → vertical speed.** `Δh = h_cmd − h`. Raw vertical speed = clamp(0.4 Δh, −105, 135) ft/s, reduced in magnitude to `sqrt(2 × 7 ft/s² × |Δh|)`. Slew the vertical-speed command at +16 and −13 ft/s².
2. **Vertical speed → load.** `a_z = clamp(1.1 (v_z,cmd − v_z), −16, 20)` ft/s². `n = clamp((cos γ + a_z/g) / max(cos φ, 0.15), 0.2, 5)`.
3. **Load → α.** Find α on the rising branch −5…20° where `−CZ(α) q̄ S = n m g`. A direct α command bypasses steps 1–2.
4. **α → elevator.** Find feedforward elevator that makes static Cm zero at the target α, including CG offset. Turn feedforward: `Ω ≈ g tan(φ)/V`, `q_ff = Ω cos θ sin φ`, `r_ff = Ω cos θ cos φ`. Then, with errors expressed in degrees and degrees/s:
   `δe = δe_ff + s [1.6 (α−α_cmd) + I_α + 1.25 (q−q_ff)]`.
   Integrate `I_α` with gain 0.8 on the α error, clamp to ±15°, conditional integration when saturated. Positive elevator pitches down, which determines the sign of the α and pitch-rate errors.
5. **Bank → aileron.** `p_cmd = clamp(1.6 wrap(φ_cmd−φ), −1.5, 1.5)` rad/s. `δa = clamp(−s 0.32 (p_cmd−p) , ±21.5°)`, using degrees/s in the bracket. Positive aileron rolls left.
6. **Coordination → rudder.** `δr = clamp(s [−0.8 β + 0.35 (r−r_ff)], ±30°)`, degrees and degrees/s.
7. **Speed → throttle.** Estimate drag along the air-relative velocity. Required force = drag + `m g sin γ + m (0.35 (V_cmd−V) + I_v)`, with V in ft/s. Divide by `cos α cos β`, invert engine thrust, and clamp throttle to 0…1. Integrate `I_v` at 0.04 (V_cmd−V), clamp ±8 ft/s², with conditional anti-windup [L13].
8. **Actuators every substep:** `δ ← δ + clamp((δ_cmd−δ)(1−exp(−h/0.0495)), ±rate h)`. Prototype rates: elevator 60°/s, aileron 80°/s, rudder 120°/s; rudder rate is [P].

Below 5 m/s, freeze integrators, flag low speed, and hold a bounded command [P]. The controller is intended for upright flight; vertical and inverted attitudes remain flagged for DF-2.

Scratch run [C]: 180 s profile from note 366, one aircraft, legacy atmosphere and gravity, independent midpoint integration at 240 Hz, controller at 60 Hz, engine and actuator dynamics included.

| Check | Result |
|---|---|
| Speed at 0 → 20 s | 85.0 → 163.6 m/s |
| Altitude at 50 s | 997.9 m (target 1,000 ± 30) |
| Last 10 s of 2, 3, 4 g turns, mean load | 1.994, 2.982, 3.932 g |
| Maximum \|β\| over whole run | 0.809° |
| α range; maximum Mach | −0.34…10.75°; 0.703 |
| Altitude at 180 s | 398.2 m |
| Minimum altitude | 297.8 m |

The first version, without vertical-speed slewing and braking, ended the climb at 1,038.4 m and failed the 1,000 ± 30 m gate. This controller test did **not** run through PhysicsWorld, and did not cover the heavier second aircraft or crosswind; those remain build gates.

## 10. Cartograph

Both `.cartograph/departments` and `.cartograph/library` were already linked. Rechecked the 71 current `widget.json` files, excluding history, and searched widget source for relevant functions. No library file was edited.

| Widget | Fit for DF-1 |
|---|---|
| universal-rigid-rotation-nim | **Use through the existing world integrator.** `gyroImplicitEulerBody` already supplies gyro motion. |
| universal-inertia3d-nim | **Use** `symEigen3x3`, `inertiaWorldInv`, `diagonalInertia`; reorder principal axes to remain near body axes. |
| universal-quat3d-nim | **Use** for aerodynamic/principal conversion and live orientation. |
| universal-variable-mass3d-nim | **Use** `gimbalStep` through `vmGimbalStep` for actuator rate limits. It has no first-order lag; feed it the lagged target. |
| universal-fp-state-hash-nim, universal-binary-codec-nim, universal-finite-check-nim | **Use** for hash, optional snapshot chunk, and validation. |
| universal-curve-validation-nim | **Use** for traces and convergence. Its 1-D reference curve clamps endpoints and has no separate out-of-range flag in the API recorded in note 366; optional for individual 1-D tables only. |
| universal-drivetrain-nim | **Partial:** `ledgerRelativeResidual` divides by total absolute transferred energy and returns infinity for nonzero imbalance with zero flow. Could normalize energy residuals; flight still needs its own ledger. |
| universal-cfd-dem-closures-nim | Poor fit for nonuniform aerodynamic tables, as in note 366. |
| universal-sym-eigen-nim, universal-marine-hydro3d-nim | Specialized symmetric eigensolver and dispersion root; not a general trim solver. |
| Existing body accumulators | **Do not use** for flight impulses, for the reasons in section 3. No separate generic force-accumulator widget was found. |

No dedicated PID/controller, general root-finding/Newton/trim, or generic nonuniform multidimensional interpolation widget was found. Write small flight kernels and propose multilinear interpolation and the bounded Newton solver for later extraction.

## 11. API and test-plan refinements

Add to note 366 [P]:

```nim
# dynamics/world_flight.nim
proc beginFlightSubstep[T](w: var PhysicsWorld[T]; h: T)
proc stepFlightSubstep[T](w: var PhysicsWorld[T]; h: T)
proc endFlightSubstep[T](w: var PhysicsWorld[T]; h: T)
proc finishFlightFrame[T](w: var PhysicsWorld[T])
func flightEnergyLedger*[T](w: PhysicsWorld[T]; id: AircraftId): FlightEnergyLedger

# flight/controller.nim
type
  FlightControlMode* = enum fcmDirect, fcmDirectBypassActuators, fcmAutopilot
  AutopilotCommand*[T] = object
    altitudeM*, airspeed*, bank*: T
    useAlpha*: bool
    alpha*: T
proc setAutopilot*[T](w: var PhysicsWorld[T]; id: AircraftId; cmd: AutopilotCommand[T])
```

`FlightEnergyLedger` stores float64 physical and discrete channels. `TrimResult` adds `reason`, `iterations`, and required thrust.

Additional gates [P], f32 and f64:
- **G10 principal frame:** collider points equal authored points; reconstructed inertia equals input tensor; torque-free asymmetric rotation does not double-count gyro terms.
- **G11 energy:** constant-thrust trimmed case above, plus torque-free rotation and a contact case. Discrete closure relative to transferred energy ≤ 1e-10 f64 and ≤ 1e-5 f32, with an absolute floor; physical error decreases approximately first order. Report absolute joules.
- **G12 persistence:** save between controller ticks and continue bit-identically; restore an old snapshot without FLGT into a world containing aircraft and confirm flight state clears; rollback step restores flight state.
- **G13 parallel kernels:** force Kernel 2 by lowering intra-island thresholds and creating enough contacts; create multiple islands to check that Kernel 3 is disabled when aircraft exist. Compare with serial.
- **G14 engine:** sea-level idle, military, maximum values; intermediate 25, 50, 75, 100% power; continuity at 50.
- **G15 controller:** 60 Hz tick counts at 24/30/48/60/120/240 Hz and different substep counts; saturation and anti-windup; aircraft remains awake with sleeping enabled.
- Replace G7's expectation that 9 g at 900 ft/s is infeasible with the corrected throttle 0.9243, and use 4 g at 700 ft/s, 30,000 ft for the thrust-infeasible case.

## 12. Sources

- [L1] L. T. Nguyen et al., NASA TP-1538, Dec 1979, NTRS 19800005879; local research copy from https://archive.org/details/NASA_NTRS_Archive_19800005879.
- [L2] 17 U.S.C. §§102, 103, 105: https://www.copyright.gov/title17/92chap1.html.
- [L3] NASA, Use of NASA STI: https://sti.nasa.gov/disclaimers/ (only the search-result excerpt was read; direct fetches timed out).
- [L4] F. R. Garza, E. A. Morelli, NASA/TM-2003-212145, Jan 2003, NTRS 20030013626; https://archive.org/details/NASA_NTRS_Archive_20030013626.
- [L5] Caltech F-16 model: https://www.cds.caltech.edu/~murray/projects/afosr95-vehicles/models/f16/.
- [L6] DAVE-ML F-16 model: https://daveml.org/examples/F16_aero.dml, https://daveml.org/examples/F16_aero.html, https://www.daveml.org/examples/index.html.
- [L7] NASA media usage guidelines: https://www.nasa.gov/nasa-brand-center/images-and-media/ (search excerpt). Third-party material on NASA sites remains subject to the owner's rights.
- [L8] https://github.com/nasa/DAVEtools/blob/master/LICENSE.html, read through the GitHub license API.
- [L9] Feist Publications v. Rural Telephone Service, 499 U.S. 340 (1991): https://www.law.cornell.edu/supremecourt/text/499/340.
- [L10] 17 U.S.C. §103(b), same URL as [L2].
- [L11] MIT OpenCourseWare 16.333, Aircraft Stability and Control, Fall 2004, Lecture 13, Aircraft Longitudinal Autopilots: https://www.ocw.mit.edu/courses/16-333-aircraft-stability-and-control-fall-2004/76c576f96472bf3052a038afba82feea_lecture_13.pdf (search excerpt).
- [L12] R. W. Beard, T. W. McLain, Small Unmanned Aircraft: Theory and Practice, §6.4.2: https://www.et.byu.edu/~beard/classes/ece674/uavbook.pdf (search excerpt).
- [L13] NASA NTRS 20050204001, Linear-Parameter-Varying Antiwindup Compensation for Enhanced Flight Control Performance: https://ntrs.nasa.gov/citations/20050204001 (title and search excerpt only).

## 13. Next steps

Cycle 358 freezes the redistribution decision, boundary policy, corrected turn gate, integration phases, and tolerance set. Cycle 359 builds DF-1. Stevens & Lewis book values remain unverified.
