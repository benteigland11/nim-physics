# Note 294 — Slice 74 Probes: Tendon Integration into the Live World

**Cycle 293 (Slot 1 — Build Slice 74, Even Creative Physics Track).** Baseline: e3282ac. Follows Note 293. Research only; Cycle 294 freezes the spec and Cycle 295 builds. No engine source was changed.

## 1. Summary of decisions for Cycle 294

1. Solve tendons after joints in all three TGS loops, with one accumulated impulse per row. Warm-start from the previous substep. Elastic relaxation repeats the same constitutive equation using the frozen start-of-substep geometry; hard relaxation removes only the position-correction bias.
2. Select sphere sides by the winding of the side site projected into the endpoint plane. Allow lift-off to a straight path. At degenerate antipodal configurations, prefer the stored previous wrapping plane.
3. Use the projected end-state-gated damping law: no impulse if the tendon starts slack and the solved end position is still slack. Allow an optional independent hard maximum-length row.
4. Reject reduced-coordinate articulation attachments in v1. The coupled impulse itself is feasible, but articulations run in a separate post-solve phase.
5. Match existing hinge and prismatic conventions, store unwrapped hinge angles, hook every destruction path, and re-reference attachments in `vmShiftBody`. Only `tryStepRollback` restores a failed step, correcting Note 293's statement about `tryStep`.

## 2. Prototype and scope

`vault/prototypes/cycle293_tendon_integration_probe.nim`, compiled with:

~~~sh
nim c -d:release --hints:off --warnings:off --parallelBuild:1 --nimcache:/tmp/c293/nimcache -o:/tmp/c293/probe vault/prototypes/cycle293_tendon_integration_probe.nim
~~~

It imports the real engine. The real `PhysicsWorld` was stepped for lowering/raising onto a floor, hinges, prismatic joints and checkpoints; articulation runs used the real `Articulation`. Because this cycle did not change `src/`, the real-world tendon impulses were applied **between** world steps with one substep per step. The relaxation and coupled-chain comparisons are reduced 1D models of the TGS order. None of these results demonstrates an in-engine tendon solver or parallel tendon determinism.

## 3. OQ-S74-1 — TGS loops, warm starting and relaxation

### 3.1 Actual loops

Default `defaultSolverConfig` in `src/nim_physics/dynamics/solver.nim`: 4 substeps, 2 velocity iterations, warm starting and relaxation enabled, `soCanonical`.

| Path | Current order | Tendon insertion |
|---|---|---|
| `runSerialSubsteps`, `world.nim:7215` | `integrateBodyForces` → `stepPreSolveFieldsSubstep` → warm-start or reset contacts and joints → velocity iterations (contacts, then `solveJoints(..., true)`) → `integrateBodyPosition` → one relaxation (contacts, then `solveJoints(..., false)`) → `accumulateJointSubstepImpulses` → `stepPostSolveSubsystemsSubstep` | Prepare tendons after pre-solve fields. Warm-start/reset after joints. Solve after joints in each velocity iteration and in relaxation. Accumulate after joints. |
| `substepTeamWorker`, `world.nim:7489` | One substep per team invocation; contacts colored by `runSubstepColorPhase`; thread 0 handles overflow contacts and all joints inside barriers. `stepParallelUnchecked` calls post-solve subsystems after the team returns. | Add tendon presence to `hasSerialTail`, whose current value is `ovLen > 0 or w[].joints.len > 0`. Run the same canonical tendon pass on thread 0 inside the existing serial-tail barriers. |
| `islandTaskWorker`, `world.nim:7558` | Each active island runs all substeps using `islandContacts` and `islandJoints`; final restitution follows. | Add `WorldScratch.islandTendons`, filled in ascending tendon order by `partitionIslandsForParallel`, and use it in all phases plus accumulation. |

If `hasSerialTail` is not extended, a team-parallel world containing tendons but no joints and no overflow contacts skips tendons entirely.

`stepParallelUnchecked` chooses island parallelism first, then team parallelism for colored modes when enough contacts exist, otherwise the serial kernel. Islands are disabled by `canRunIslandParallel` when pre-solve fields or post-solve subsystems are active. **Do not** add tendons to `hasActivePreSolveFields` or `hasActivePostSolveSubsystems`, because that would disable island parallelism for every tendon world. Prepare tendons separately at the beginning of each substep.

Do not insert tendons into contact color buckets in v1. A later parallel colored tendon pass could use `universal-hypergraph-coloring-nim`, but only while preserving deterministic results.

### 3.2 Islands and equality between kernels

- In `prepareIslandsAndColors`, resolve tendon body handles to dense indices and add edges among **dynamic** bodies of every intact tendon, including dynamic wrapping obstacles and body-attached side sites. Never merge islands through static or kinematic supports. Connect slack tendons too, so a tendon becoming taut during a frame cannot touch two independently scheduled islands.
- Wake all connected dynamic bodies if their sleep states differ, as joints do.
- Assign each tendon to the island of its first dynamic body. Add tendon work to `islandWork`, and reserve the new scratch arrays in `reserveScratch`.
- Island workers skip sleeping islands and would not visit tendons without dynamic bodies. Use one explicit rule for sleeping and non-dynamic tendons in every kernel. Freeze sleeping tendons consistently; update winch and activation state of all-static/kinematic tendons once per substep in a deterministic pass.
- When a kinematic or static anchor moves, wake attached bodies through the transform setters (see §7).

### 3.3 Solver law

Freeze path length, merged Jacobian and effective inverse mass once per substep, after variable-mass updates. Update winch length and muscle activation exactly once there, never inside iterations.

For elastic tension, with `C = L − L₀` and `D = h(hk + c)`:

`Λ′ = max(0, [h k C + D (J v + W Λ)] / [1 + D W])`.

Apply `−(Λ′ − Λ) Jᵀ`. This is algebraically the Note 293 update without dividing by `D`. Omit the maximum for bilateral fixed tendons. Skip a row if `W = 0` or if elasticity and damping are both zero. Include kinematic velocities in `J v`, but give kinematic and static bodies zero response. Merge repeated bodies before computing `W`.

**Warm start.** Store the final accumulated impulse of each row. If `enableWarmStarting`, apply it once at the start of the next substep along the new Jacobian, scaled by `h / h_previous` if the substep duration changed. If disabled, reset to zero, matching `resetOneJointImpulses`. Discard the stored impulse without applying it when the route switches discontinuously, when the tendon is recreated, or after a teleport. If a warm-started tendon has become slack, the projected solve must reverse that impulse; do not merely zero the stored value.

**Relaxation occurs after position integration.**
- Elastic and muscle rows: use the same accumulated impulse and the same frozen start geometry and `C`. The spring force is physical, so it must not be removed like a positional bias.
- Hard rows: in the biased phase, use `C/h` for separation (`C < 0`) and `β C/h` for violation (`C ≥ 0`). Recommend `β = 0.2`, optionally capping correction speed. In relaxation, retain the accumulated impulse and remove the violation bias: enforce `J v ≤ 0` if the tendon ended at or beyond the limit, or `J v ≤ −C_end/h` if it ended separated.
- If relaxation is disabled, keep the biased-phase result.
- Record rupture and reported tension **once**, from the final impulse after relaxation. Do not sum impulses across iterations.

### 3.4 Measurements

Reduced elastic suspension, h = 1/240 s, 2 s, m = 2 kg, k = 200 N/m, no physical damping; equilibrium extension 0.0981 m.

| Relaxation variant | f64 x (m) | f64 v (m/s) | f64 tension (N) | Max energy change relative to initial, f64 (J) |
|---|---:|---:|---:|---:|
| None | 0.112428 | −0.310838 | 22.4855 | −0.000467 |
| Retained impulse, frozen geometry | 0.112428 | −0.310838 | 22.4855 | −0.000467 |
| Retained impulse, post-integration position | 0.108064 | −0.204446 | 21.4423 | −0.000468 |
| Fresh extra impulse | 0.098836 | 0.759652 | 39.5001 | +2.152766 |

Warm starting on and off printed identical values at this precision. f32 matched the displayed positions and tensions in every row.

A reduced chain of two hanging masses (1 kg and 3 kg, two elastic tendons, k = 400 N/m, c = 2 N·s/m) gave maximum constitutive error: 0.0001 N without relaxation, 0.0000 N with retained frozen relaxation, 0.4449 N with post-position relaxation, and 0.4840 N with a fresh extra impulse. The fresh extra impulse also raised energy by 2.196066 J. f32 printed the same error values.

Hard cable, m = 1 kg, initially violated by 0.02 m: after the first substep, velocity was −4.800000 m/s for β = 1 and −0.960000 m/s for β = 0.2 without relaxation. With relaxation both were 0.000000 m/s. A slack catch from −0.2 m ended at x = 0 and v = 0 with holding tension 9.8100 N for every variant. Same results in f32 and f64.

### 3.5 Real-world split probe

A 2 kg sphere hung from a fixed point above a floor whose top supports the sphere center at y = −1.1 m. The rest length started at 1 m, paid out by 0.4 m, then reeled back in.

| Case | Suspended length / tension | Lowered onto floor: length / tension | Raised again: length / tension |
|---|---|---|---|
| Elastic f64 | 1.098100 m / 19.6200 N | 1.100276 m / 0 N | 1.098100 m / 19.6200 N |
| Elastic f32 | 1.098101 m / 19.6200 N | 1.100278 m / 0 N | 1.098101 m / 19.6200 N |
| Hard f64 | 1.000000 m / 19.6200 N | 1.100276 m / 0 N | 1.000000 m / 19.6200 N |
| Hard f32 | 1.000000 m / 19.6200 N | 1.100278 m / 0 N | 1.000000 m / 19.6131 N |

The floor penetration was 0.000276 m (f64) / 0.000278 m (f32). This supports the intended suspension → slack landing → lifting sequence, but the split application is not a substitute for the build's in-solver tests.

Contact restitution runs once at the end of the frame (`applyRestitution`, `restitutionTeamWorker`, and the end of `islandTaskWorker`), after the last tendon solve. Leave that unchanged in v1 and record it as OQ-S74-8.

## 4. OQ-S74-2 — Sphere side selection and degeneracies

MuJoCo's `mju_wrapGeom` builds the plane from the two endpoints and the center, projects the side site into that plane, and uses the winding of endpoint → side → endpoint. If the straight segment is clear and has the same winding, it remains straight [1–3]. Jolt's pulley avoids wrapping geometry by using two fixed world points [5].

The Cycle 292 prototype forced a wrapped path for every positive `side`, including clear segments. Do not carry that behavior into the engine.

**Recommended rule.**
1. Compute endpoint vectors relative to the obstacle center. For a cylinder, first remove axial components. If either endpoint is inside or on the surface, raise the geometry fault.
2. If a straight segment is clear and there is no side site, return the straight path.
3. Build the great-circle plane from the endpoints. Project a side site orthogonally into that plane. Orient the plane basis so the second endpoint lies at angle `φ ∈ [0, π]`.
4. Compute `Ω = angle(A → S) + angle(S → B)`, each the signed shortest angle. Choose the short direction if `|Ω − φ| < π`, otherwise the opposite direction. If the chosen short direction does not intersect the obstacle, use the straight path.
5. Store the arc midpoint in the **obstacle's local frame**. If the endpoints are antipodal, use that stored midpoint first, then the side site, then `duffOnb`, to define the plane.
6. If the side site projects to the center, use previous history only to define a degenerate plane; otherwise fall back to the shortest path. Reject side sites inside the obstacle in v1; MuJoCo's inside wrapping is out of scope.
7. Coincident endpoints return a zero-length straight path and zero gradient. Do not generate a spontaneous full loop.

A sphere differs from a cylinder: the exterior of a solid sphere in 3D has no distinct winding classes, and the longer great-circle route is unstable to out-of-plane motion. A side site selects the desired branch but applies no force itself. Do not promise strict 3D homotopy preservation for spheres.

### Measurements

R = 0.5 m, endpoints at radius 1 m.

- **Antipodal sweep**, 201 samples across the antipode, out-of-plane side site (0, 0.8, 0.6). Length stayed continuous for every rule (maximum sampled change 0.001020 m). Maximum change of the endpoint gradient: default shortest path **1.000000**; winding side selection with side-first fallback **0.316228**; winding with history-first fallback **0.000000**; persistent tracking without a side site **0.000000**. Same in f32 and f64. At the exact antipode, an out-of-plane side site creates a different plane from the neighboring configurations; retaining the previous plane avoids that single-sample jump.
- **Full orbit** around the sphere, side site (−1, 1, 0.7), excluding the exactly coincident start/end samples. Default shortest path had maximum length change 0.008726 m (f32 0.008727), but gradient change 1.000000 at the antipodal switch. Winding side selection had one snap at 315.5°, length change **2.676450 m** (f32 2.676449). A simpler half-plane dot-product rule had no length jump above 0.05 m in this particular orbit (maximum 0.008726 m), but wrapped in 479 of 719 samples versus 390 for winding, because it can keep a tendon wrapped when winding would allow lift-off.
- **Clear segment** A=(−1, 0.7, 0), B=(1, 0.7, 0): a side site on the same side at z = 0, 1 or 5 gave the straight length 2.000000 m. The opposite side site gave a wrapped length 3.259865 m. A side site perpendicular to the plane fell back to the straight path.
- Moving a side site through the plane normal changed the gradient by at most **0.995037** for non-antipodal endpoints, a genuine side reversal. For antipodal endpoints with no previous history, the plane instead followed the moving side site continuously (maximum sampled gradient change 0.007854).
- Exact antipodal length was 2.255650 m in both directions; coincident endpoints returned length 0.

Use winding selection because it matches MuJoCo and permits lift-off; add the history-first degenerate fallback. Discard warm-start tension across a discrete side switch. Test lift-off, the side-site cut, and antipodal crossings as separate cases.

## 5. OQ-S74-3 — Slack damping and combined limits

MuJoCo documents cable tendons as pull-only, with damping inactive while slack [1]. Four laws were compared on a 1 kg mass, k = 1000 N/m, c = 100 N·s/m, h = 1/240 s, zero gravity:
- **combined:** project the full implicit spring-damper expression.
- **current-gated:** zero damping and spring whenever the substep starts slack.
- **end-gated:** compute the combined solution; if the substep starts slack and that solution also ends slack, set the impulse to zero.
- **crossing spring-only:** when starting slack, apply only the implicit spring for that crossing substep.

For a slow step from C = −0.001 m at 0.1 m/s, the combined law applied **0.02736077 N·s** even though it ended slack at −0.00069734 m. The other three applied zero. f32 combined impulse: 0.02736078 N·s.

Sweep: 7 initial speeds (0.1 to 100 m/s) × 6 initial positions (−0.2 to 0.02 m) = 42 cases, 480 substeps each, warm-started.

| Law | Worst relative energy rise, f64 | Worst relative energy rise, f32 | First impulse at 100 m/s, C=−0.01 m | Max extension at 100 m/s |
|---|---:|---:|---:|---:|
| combined | 0 | 0 | 30.237288 N·s | 0.809863 m |
| current-gated | 0.01736111 | 0.01736111 | 0 | 1.138000 m |
| end-gated | 0.000694444 | 0.000694447 | 30.237288 N·s | 0.809863 m |
| crossing spring-only | 0 | 0 | 1.665529 N·s | 1.118580 m |

The maximum extension scans all sampled runs at that speed. All measured impulses were nonnegative. In a separate release test, a stale warm impulse of 0.3 N·s on a slack tendon was fully reversed by every law, restoring velocity −2 m/s.

**Recommendation:** freeze the **end-gated** law as default. It prevents premature slack tension while still catching a fast crossing in the same substep. Its measured energy rise is well below the draft S74-6 limits (1% f64 / 2% f32); add this sweep to S74-8. If Cycle 294 prefers the slightly different combined law because it showed no energy rise in this sweep, document its premature slack force. Do not use current-gated, which exceeded the draft f64 energy limit.

Fast catches still produce large transient extensions under backward Euler. Keep the Note 293 guidance to reduce substeps for fast impacts.

**Two rows:** allow an elastic tendon to have an optional hard maximum length, with separate accumulated impulses solved in fixed order: elastic, hard, muscle. Require `maxLength ≥ restLength` for spatial tendons and define behavior when a winch changes either. In a reduced test with elastic k = 1000, c = 5, hard limit 0.02 m, starting at −0.1 m and 5 m/s, the maximum extension was **0.02000000 m** and peak hard impulse **3.833717 N·s** (f32 0.02000000 m and 3.833714 N·s). Report the sum and each component separately.

**Muscle check.** A 0.1 kg mass pulled by a 500 N muscle with maximum shortening speed 2 m/s: explicit muscle force reached shortening speed **20.833333 m/s** within 20 substeps; the linearized implicit solve ended at **2.000000 m/s**. f32: explicit 20.833336, implicit 2.000000. Use the implicit, dissipative linearization and clamp tension to ≥ 0.

## 6. OQ-S74-4 — Articulation coupling

`src/nim_physics/dynamics/articulation.nim` provides `linkWorldTransform`, `linkWorldPointVel`, `worldPointWrenchInLink`, `queryFullTreeImpulseResponse`, `queryPairSpatialInvMass`, `applyImpulseFullTree`, and joint impulse helpers. Articulation links are separate from the rigid-body arena. `stepArticulationsSubstep` runs from `stepPostSolveSubsystemsSubstep`, after the rigid TGS iterations; its own coupled iterations are near `world.nim:3795`.

For links on one articulation, `W` must include cross terms. Querying `queryFullTreeImpulseResponse` once per participating link and contracting against all link wrenches gives the exact scalar response. Add a generalized multi-link query later to do this in one tree sweep.

Measured on a three-link chain with a tendon through all three links:

| Base | W coupled, f64 | W diagonal-only, f64 | Initial length rate | Rate after coupled impulse | Rate after diagonal-only impulse |
|---|---:|---:|---:|---:|---:|
| Fixed | 0.016543 | 0.955744 | 0.070392 | 0.000000 | 0.069174 |
| Floating | 0.120326 | 1.990964 | 0.070392 | 0.000000 | 0.066138 |

f32 coupled values: 0.016542 and 0.120326; remaining diagonal-only rates 0.069174 and 0.066138. Treating links independently almost completely fails to stop extension. A one-second elastic articulation run reduced energy from 0.015233 to 0.015160 J (fixed) and from 0.144410 to 0.140265 J (floating); f32 matched these printed values.

**Recommendation:** explicitly reject articulation attachments in v1. The impulse math is sound, but integrating it requires a distinct attachment type, a second solver hook, mixed rigid/articulation coupling, and articulation lifecycle and snapshot changes. Maximal-coordinate hinges and prismatic joints cover the v1 muscle and drum cases.

## 7. OQ-S74-5 — Joints, lifecycle, CoM and snapshots

### 7.1 Joint conventions (`src/nim_physics/dynamics/joints.nim`)

- **Hinge:** `solveOneJoint` computes `angle = arctan2(dot(cross(refA, refB), axisA), dot(refA, refB))`, with world axis and reference vectors. Positive angle is positive rotation of B relative to A. Rate is `dot(ω_B − ω_A, axisA)`. Thus for `L = c·θ`: B angular gradient `c·axisA`, A angular gradient `−c·axisA`. This agrees with Note 293.
- The hinge stores no cumulative angle. Store previous wrapped angle and unwrapped angle per tendon term; accumulate the difference wrapped into (−π, π]. Initialize from the joint's own current angle, so several tendons on one joint agree.
- **Prismatic:** the solver axis is `localFrameA`'s local X. Coordinate is `s = dot(d, a)`, `d = (p_B + r_B) − (p_A + r_A)`. Exact gradient:
  - B: linear `+a`, angular `r_B × a`
  - A: linear `−a`, angular `−r_A × a + a × d`

  The axial motor and limit code in `solveOneJoint` uses only the anchor terms. The extra term `a × d` vanishes when `d` is parallel to `a`; a fixed tendon should use the exact derivative.
- Reject fixed-tendon references to joints other than hinges and prismatic joints in v1.

Live measurements: a hinge motor at ±4 rad/s for 2 s produced wrapped angles ±1.716815 rad and unwrapped angles **±8.000000 rad** (f32 ±7.999998). A prismatic motor moved in the positive +X direction to 0.452083 m in 0.5 s. With an off-axis displacement (0.3, 0.2, 0), finite difference of prismatic coordinate under rotation was 0.200000 (f32 0.200003), equal to the exact extra term 0.200000; the existing anchor-only angular term was zero.

### 7.2 Lifecycle hooks

| Event | Existing code | Required tendon action |
|---|---|---|
| Add | `addJoint`, `world.nim:986` | Validate everything before mutation; insert into a free slot or append; initialize angle/wrap history; wake participants. |
| Remove tendon | new `removeTendon` | Check index, alive flag and generation. Return false for stale handles. Mark dead, release logical storage, wake remaining bodies. Retain generation for reuse. |
| Remove joint | `removeJoint`, `world.nim:1012` | Remove fixed tendons referencing that joint. |
| Break joint | `finishStepPostSolve`, `world.nim:3222–3245` | Breakable joints are disabled directly here without calling `removeJoint`; cascade to dependent fixed tendons. |
| Destroy body | `destroyBody`, `world.nim:632` | Process before `w.arena.destroyBody(h)`. Remove spatial tendons referencing the body as a site, obstacle or side site, and fixed tendons referencing its joints. Wake survivors. |
| Fracture | `stepBrittleFracture` calls `destroyBody(parentH)` at `world.nim:3084` | Inherits `destroyBody`; do not silently transfer attachments to fragments in v1. |
| Swap-remove | `BodyArena` changes dense indices | Persist only generational body and joint handles; refresh dense caches each frame. |
| Teleport | `setBodyPos`, `setBodyRot`, `setBodyTransform` | Reset affected warm impulses and wrapping history; update hinge angles by the wrapped difference while preserving accumulated turns. Wake attached dynamic bodies even if the moved body is static or kinematic. |
| CoM shift | `vmShiftBody`, `world_variable_mass.nim:83` | Subtract body-frame `dc` from every local site, obstacle center and side site on that body. Leave axes, local history directions and world-fixed points unchanged. Discard cached Jacobians. Jolt performs the same local-anchor correction in `PulleyConstraint::NotifyShapeChanged` [5]. |

`vmShiftBody` runs inside `stepPreSolveFieldsSubstep`, so tendon preparation must happen after it. Queries between frames must use committed `sims.pos/rot`, as `vmBoundaryPose` explains; queries during substeps use `bodySubstepTransform`.

Sleeping: an active winch or changing muscle excitation must wake connected bodies. In `finishStepPostSolve`, prevent the island from sleeping while a winch is moving or activation is still changing. Exclude broken tendons from island connectivity in subsequent frames.

### 7.3 Snapshots, faults and determinism

- Follow the VMAS pattern in `src/nim_physics/dynamics/snapshot.nim`: add `ssTendons` as bit 14, tag `TEND`, set `NumChunkRanks` from 23 to 24, and assign rank 23. `walkChunks` requires each subsystem chunk rank to equal `9 + ord(subsystem)`.
- Update `coveredSubsystems`, `SnapshotStage`, `encodeSnapshot`, decoding dispatch, `applySubsystems`, and limits. Write the chunk whenever any tendon records exist, including removed slots, so generations survive. If an old snapshot lacks the chunk, clear the target tendons except for the existing legacy partial-snapshot exception.
- Serialize definitions, fixed-joint unwrapped angles, local wrapping history, rest lengths, commands, activation, warm impulses, previous substep duration, rupture state, events and work ledgers. Validate finite values, references to staged bodies and joints, array bounds and nonnegative unilateral impulses before committing the staged restore.
- Hash tendon state in `worldStateHash` only when tendon records exist, preserving hashes of worlds without tendons.
- **Correction to Note 293:** `tryStep` and `tryStepParallel` call `guardedWorldStep`, which reports and latches a fault but does not roll back. Rollback is provided by `tryStepRollback` and `tryStepParallelRollback` in `snapshot.nim:4039–4071`. Add a deterministic tendon fault aggregated by lowest tendon index, and return it through `collectStepFault`. In parallel islands, store faults per tendon rather than racing on a global first-writer value.
- Preserve canonical slot order in all solver passes, avoid allocations in steady state, and retain `-ffp-contract=off` from `config.nims`.

A real-world checkpoint of a single body saved, stepped, restored and replayed with identical hashes in both f32 and f64. This only confirms the existing checkpoint API; no tendon chunk exists yet.

## 8. Cartograph

`.cartograph/departments` and `.cartograph/library` were already linked; `cartograph link` was not run. The only department is **woodworking**, which concerns furniture and woodworking tools; it has no physics solver or tendon widget. Searched 63 current widget manifests for related constraint and solver terms, and searched library contents for tendon, pulley, winch, geodesic and capstan. No widget implements tendons, pulleys, muscles or geodesic wrapping around obstacles.

| Widget | Nim support | Fit for this integration |
|---|---|---|
| `universal-mooring-cable3d-nim` 1.1.0 | Pure Nim, f32/f64 | Partial reference for tension-only behavior and damping; distributed cable, not a scalar routed tendon. |
| `universal-swing-twist3d-nim` 1.0.0 | Pure Nim, f32/f64 | Partial. Provides twist angles and Jacobians; the hinge itself already computes the simpler reference-axis angle. Still requires world-level unwrapping. |
| `universal-featherstone-aba-nim` 1.2.0 | Pure Nim, f32/f64 | Good underlying impulse machinery if articulation coupling is added later; defer with that feature. |
| `universal-onb3d-nim` 1.0.0, `universal-quat3d-nim` 1.0.0 | Pure Nim | Direct reuse: `duffOnb`, tangent reprojection and attachment transforms. |
| `universal-gen-arena-nim` 1.2.0 | Pure Nim | Option for generational handles. Existing joint-style stable slots are also sufficient; avoid swap-removal that changes canonical tendon order. |
| `universal-hypergraph-coloring-nim` 1.0.0 | Pure Nim | Possible later parallel tendon coloring; not needed for the serial-tail v1. |
| `universal-rigid-face-coupling-nim` 1.0.0 | Pure Nim | Low. Gathers wrenches and inverse-mass responses for grid faces; not a general multi-body tendon Jacobian. |
| `universal-cosserat-rod3d-nim` 1.2.0 | Pure Nim | Low; different distributed bending model. |
| `universal-pair-events-nim` 1.0.0 | Pure Nim | Low; tracks contact-pair events. A tendon-specific rupture list is simpler, like `lastBrokenJoints`. |
| `universal-binary-codec-nim` 1.0.0, `universal-finite-check-nim` 1.1.0, `universal-fp-state-hash-nim` 1.0.0 | Pure Nim | Direct reuse for snapshots, validation and hashing. |
| `universal-variable-mass3d-nim` 1.0.0 | Pure Nim | Indirect; the actual attachment update belongs in the world-level `vmShiftBody`. |

The source directories of all 14 widgets listed above were identical to their installed copies in `src/cg/`, and each has tests and examples. Import installed copies; do not duplicate them. Keep `universal-tendon3d-nim` as the extraction candidate for the build cycle. No Cartograph changes.

## 9. Other engines and literature

- **MuJoCo** [1–4]: analytic sphere/cylinder wrapping, optional side sites, pulley branches with divisors, and fixed tendons as linear combinations of joint coordinates.
- **PhysX** [6, 7]: `PxDistanceJoint` provides distance limits and optional spring behavior; reduced-coordinate articulations have fixed and spatial tendons. Spatial articulation tendons are line-of-sight constraints between links of a single articulation.
- **Bullet** [8]: `btGearConstraint` couples angular velocities about two body axes with a ratio. An archived Bullet issue discussion on pulley/belt systems mentions gear constraints [9]. This supports covering rigid drum transmissions with fixed tendons.
- **Jolt** [5]: two-body pulley with fixed world points, warm starting, reset, center-of-mass change notification and saved state.
- **XPBD** [10, 11]: accumulated multipliers make compliant constraints independent of iteration count; rigid-body XPBD extends this to rigid constraints. Slice 74 keeps the accumulated-impulse principle inside the existing TGS solver.

## 10. Freeze checklist for Cycle 294

1. Freeze the three solver insertion points, team-tail condition, island partitioning and sleeping behavior in §3.
2. Freeze end-gated damping, optional hard second row, and hard correction factor.
3. Freeze winding side selection and history-first antipodal fallback.
4. Freeze maximal-body-only attachments and the exact prismatic Jacobian.
5. Specify rollback tests with `tryStepRollback`; specify TEND bit 14 / rank 23.
6. Add gates: tendon-only team world, three-body tendon island connectivity, warm-start release, relaxation anti-double-counting, joint breakage cascade, and CoM shift of side sites.

## Sources

1. MuJoCo, XML Reference source, spatial tendons and side sites. https://raw.githubusercontent.com/google-deepmind/mujoco/main/doc/XMLreference.rst
2. MuJoCo, Modeling, Tendon wrapping. https://raw.githubusercontent.com/google-deepmind/mujoco/main/doc/modeling.rst
3. MuJoCo source, `wrap_circle` and `mju_wrapGeom`. https://raw.githubusercontent.com/google-deepmind/mujoco/main/src/engine/engine_util_misc.c
4. MuJoCo source, tendon length and moment assembly. https://raw.githubusercontent.com/google-deepmind/mujoco/main/src/engine/engine_core_smooth.c
5. Jolt Physics, PulleyConstraint. https://raw.githubusercontent.com/jrouwe/JoltPhysics/master/Jolt/Physics/Constraints/PulleyConstraint.h and https://raw.githubusercontent.com/jrouwe/JoltPhysics/master/Jolt/Physics/Constraints/PulleyConstraint.cpp
6. NVIDIA PhysX, PxDistanceJoint. https://raw.githubusercontent.com/NVIDIA-Omniverse/PhysX/main/physx/include/extensions/PxDistanceJoint.h
7. NVIDIA PhysX, articulation tendons. https://nvidia-omniverse.github.io/PhysX/physx/5.5.0/_api_build/classPxArticulationFixedTendon.html and https://docs.omniverse.nvidia.com/kit/docs/omni_physics/108.0/dev_guide/rigid_bodies_articulations/articulations.html
8. Bullet, btGearConstraint. https://raw.githubusercontent.com/bulletphysics/bullet3/master/src/BulletDynamics/ConstraintSolver/btGearConstraint.h
9. Bullet issue discussion, “Pulley / Belt System” (archived copy; search excerpt only). https://gitmemories.com/bulletphysics/bullet3/issues/3283
10. Macklin, Müller, Chentanez, XPBD, 2016. https://matthias-research.github.io/pages/publications/XPBD.pdf
11. Müller et al., Detailed Rigid Body Simulation with Extended Position Based Dynamics, 2020 (bibliographic record only). https://dl.acm.org/doi/10.1111/cgf.14105
