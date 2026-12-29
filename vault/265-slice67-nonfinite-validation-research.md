# 265 — Slice 67 Research (Odd Hardening Track): World-Wide Non-Finite Input Validation & Graceful Step Failure

**Cycle 264 (Slot 0 — Research wake, Build Slice 67, Odd Hardening Track).** Baseline: commit `4bf7663`.

## Question
How should `PhysicsWorld.step()` and `stepParallel()` handle NaN, ±Inf and extremely large finite inputs so that the engine fails with a useful, catchable diagnostic instead of crashing mid-step or silently corrupting the world? Selected as **Hardening Backlog #7**: generalize OQ-S63-3 (NaN articulation `fExt` → `IndexDefect`) into a world-wide validation pass.

## Candidate selection (checked against live `src/`)
| Candidate | Live status | Decision |
|---|---|---|
| **OQ-S63-3** NaN articulation wrench | Still crashes; the probe below shows the same class of problem across rigid bodies, joints, granular DEM, MPM and Eulerian fluids. | **Select.** Affects every user and every subsystem; one pair of entry points covers it. |
| OQ-S65-3 granular wall keys | Already fixed in Slice 65: `world.nim:552–554`, `granular/dem.nim:176–224` (`remapHistoryForDestroyedBody`, `shiftBodyWallKeysForNewPlane`). The OPEN_QUESTIONS line 32 entry is stale. | Skip; mark the stale line closed. |
| OQ-S65-1 / OQ-S65-5 `addParticleBox` floor count | OQ-S65-1 is fixed opt-in by `snapCount` (`cg/universal_mls_mpm3d_nim/src/mls_mpm3d_lib.nim:517–555`). Default is still `false` (`soft/mls_mpm.nim:120`). Re-measured a 0.3 m box at spacing 0.025 and origin 0: f64 default **1331**, snapped 1728; f32 default **1728**, snapped 1728. | Defer OQ-S65-5. It is a narrow default migration; changing `floor` changes existing counts. |
| OQ-S66-12 slow Slice 66 tests | Still open: `tests/test_slice66_eulerian_grid.nim` and `test_slice66_eulerian_sweep64.nim` are wrappers around `tests/slice66_eulerian_gates.nim` (last recorded 199 s and 175 s, Note 264). Could be split by precision. | Defer; developer-loop improvement only. |
| OQ-S65-6 decode 10.6× encode | Still open: staged decoder rebuilds granular Verlet lists at `dynamics/snapshot.nim:3298–3328`. | Defer; narrower performance work. |
| OQ-S66-11 smoke mass +55 % | Still present: `fluid/eulerian_grid.nim:482–509` is a clamped MacCormack scalar advection with no mass correction. | Defer to an even creative slice or a dedicated numerics slice; it changes the physics. |

Why not combine several: the other open items touch unrelated code. A single validation contract is coherent and small enough for one build wake if the field inventory is fixed in Cycle 266.

## Live code audit
- **Entry points.** `step` (`dynamics/world.nim:6820–6846`) and `stepParallel` (`:7199–7327`) return only when `dt <= T(0)`. A NaN `dt` fails that comparison, so both NaN and +Inf proceed into the broad phase. Nothing scans the world for non-finite values afterwards.
- **Creation and mutation.** `createBody` (`world.nim:424–429`) inserts the body into the BVH without checking the definition. `arena.nim:216–268` turns a NaN mass into `invMass = 0`. `applyForce` (`world.nim:579`), both `applyImpulse` overloads (`:585`, `:600`) and `applyTorque` (`:851`) add whatever they receive. `arena`, `cfg`, articulations and subsystem fields are exported and writable (`world.nim:188–225`), so setter-only checks would leave a hole.
- **Articulations.** `Articulation.fExt`, `tau`, `q`, `dq` are public (`dynamics/articulation.nim:66–82`). Featherstone ABA uses `- tree.fExt[i]` at `cg/universal_featherstone_aba_nim/src/featherstone_aba_lib.nim:565`. The captured crash path is `world.nim:3398` → `collideArtConvex` (`:3317`) → `collideWithSpeculative` (`:1008`) → `collideShapes` (`collision/analytic.nim:404–446`) → `collideBoxBox`.
- **Root cause of OQ-S63-3.** `collideBoxBox` initializes `bestFaceAxis = -1` (`collision/analytic.nim:288`). With NaN, neither `pen < 0` nor `pen < bestFacePen` is true (`:295–314`), so the axis stays −1 and `axB`/`axA` is indexed at `:365`. A finite penetration ≥ 1e30 also never updates the face axis.
- **Granular DEM.** Constructors validate (`granular/dem.nim:113–145`, `:214–224`), but public arrays can be written later. `maybeRebuildNeighbors` → `rebuildNeighbors` (`:281–301`) reaches `cg/universal_spatial_hash3d_nim/src/spatial_hash3d_lib.nim:92–95`, which converts `floor(point * invCellSize)` to `int` and overflows. The snapshot decoder already rejects `|refPos / cell| >= 1e9` (`dynamics/snapshot.nim:3304–3316`); the step path does not.
- **Eulerian.** `stepEulerianSolidsSet` converts a ratio to `int` (`fluid/eulerian_grid.nim:768–770`). CG stops on `dq <= 0` or convergence (`cg/universal_mac_grid_poisson3d_nim/src/mac_grid_poisson3d_lib.nim:157–171`); both comparisons are false for NaN, so CG can run to its iteration limit. This is a plausible explanation for the slow debug cases, not a profiled result.
- **Existing finite helpers.** `math/scalar.nim:9–11` uses `classify`; `math/vec3.nim:51`, `math/quat.nim:60` and the private helpers at `granular/dem.nim:110–111` duplicate the idea. Quaternion normalization silently returns identity for a zero or non-finite quaternion (`math/quat.nim:63–65`).
- **Sentinels.** Granular `dtDem` is +Inf for an empty system (`granular/dem.nim:249–260`). A generic scan of every float would produce false positives; validate an explicit list of primary inputs and state.
- **Snapshots.** The binary codec rejects NaN/Inf on read (`cg/universal_binary_codec_nim/src/binary_codec_lib.nim:258–275`), producing `seNonFiniteValue` (`dynamics/snapshot.nim:331`).

## Live probe
`vault/prototypes/cycle264_nonfinite_probe.nim` (Linux; each case in a forked child with a 3 s alarm). Raw release output: `vault/prototypes/cycle264_nonfinite_probe.release.txt`. Build (root `config.nims` supplies the source path):
`nim c -d:release --hints:off --nimcache:build/c264/rcache64 -o:build/c264/rel64 vault/prototypes/cycle264_nonfinite_probe.nim`; add `-d:f32` for float32; run with argument `bench` for the timing and MPM-count checks.

Scene: static floor, two touching boxes, one distant box, plus the named subsystem or joint. After 10 warm-up steps (180 for the sleeping case), one value is injected and the world takes 5 steps. 30 injection cases × 6 values = **180 injected cases per precision**, plus 7 controls. All 14 control runs (7 × 2) stayed finite. `max` is the largest finite value of that precision.

**Release results** (0 timeouts):

| Precision | Cases | Monitored state ended non-finite | Crash defect | Correct constructor rejection | Monitored state ended finite |
|---|---|---|---|---|---|
| f64 | 180 | 86 | 24 (15 IndexDefect, 9 OverflowDefect) | 3 | 67 |
| f32 | 180 | 94 | 24 (15 IndexDefect, 9 OverflowDefect) | 3 | 59 |

For the 90 NaN/±Inf cases in each precision: 55 ended non-finite, 12 crashed, 3 were rejected by `addGrain`, and 20 ended with monitored state finite. The last group is not proof that the input was harmless: 15 such saved worlds in f64 and 14 in f32 still failed to reload because of retained non-finite friction, configuration, radius or joint-anchor data. Creating a body with NaN mass was silently accepted and produced zero inverse mass.


**f64 (release)**

| Case | NaN | +Inf | −Inf | 1e20 | 1e30 | max |
|---|---|---|---|---|---|---|
| `rigid.force` | NF(b1,b2) | NF(b1,b2) | NF(b1,b2) | F | F | NF(b1,b2) |
| `rigid.torque` | F | NF(b1,b2) | NF(b1,b2) | F | NF(b2) | NF(b1,b2) |
| `rigid.impulse` | NF(b1,b2) | NF(b1,b2) | NF(b1,b2) | F | NF(b1,b2) | NF(b1,b2) |
| `rigid.pos` | NF(b1) | NF(b1) | NF(b1) | F | F | F |
| `rigid.linVel` | NF(b1,b2) | NF(b1,b2) | NF(b1,b2) | F | NF(b2) | NF(b1,b2) |
| `rigid.angVel` | NF(b1,b2) | NF(b1,b2) | NF(b1,b2) | F | NF(b1) | NF(b1,b2) |
| `rigid.rot` | NF(b1) | NF(b1) | NF(b1) | NF(b1,b2) | NF(b1,b2) | NF(b1) |
| `rigid.friction` | F | F | F | F | F | F |
| `rigid.gravity` | NF(b1,b2,b3) | NF(b1,b2,b3) | NF(b1,b2,b3) | F | F | F |
| `rigid.contactHertz` | F | F | F | F | F | F |
| `rigid.speculativeMargin` | F | F | F | F | F | F |
| `rigid.dt` | NF(b1,b2,b3) | NF(b1,b2,b3) | F | F | NF(b1,b2,b3) | NF(b1,b2,b3) |
| `rigid.create_mass` | F | F | F | F | F | NF(b4) |
| `rigid.create_pos` | NF(b4) | NF(b4) | NF(b4) | F | F | F |
| `rigid.create_radius` | F | NF(b1,b2,b3,b4) | F | F | NF(b2,b3,b4) | NF(b1,b2,b4) |
| `rigid.sleeping_pos` | NF(b1) | NF(b1) | NF(b1) | F | F | F |
| `par.force` | NF(b1,b2) | NF(b1,b2) | NF(b1,b2) | F | F | NF(b1,b2) |
| `par.pos` | NF(b1) | NF(b1) | NF(b1) | F | F | F |
| `par.dt` | NF(b1,b2,b3) | NF(b1,b2,b3) | F | F | NF(b1,b2,b3) | NF(b1,b2,b3) |
| `joint.restLength` | NF(b1,b2) | NF(b1,b2) | NF(b1,b2) | F | F | NF(b1,b2) |
| `joint.anchor` | F | F | F | NF(b1,b2) | F | NF(b1,b2) |
| `art.fExt` | IDX | IDX | IDX | IDX | IDX | IDX |
| `art.tau` | IDX | IDX | IDX | IDX | IDX | IDX |
| `art.q` | IDX | IDX | IDX | F | F | F |
| `gran.vel` | OVF | OVF | OVF | OVF | OVF | OVF |
| `gran.constructor` | REJ | REJ | REJ | OVF | OVF | OVF |
| `mpm.vel` | NF(mpm) | NF(mpm) | NF(mpm) | NF(mpm) | NF(mpm) | NF(mpm) |
| `mpm.pos` | NF(mpm) | NF(mpm) | NF(mpm) | NF(mpm) | NF(mpm) | NF(mpm) |
| `euler.u` | NF(euler) | NF(euler) | NF(euler) | F | F | NF(euler) |
| `euler.density` | NF(euler) | NF(euler) | NF(euler) | F | F | NF(euler) |

**f32 (release)**

| Case | NaN | +Inf | −Inf | 1e20 | 1e30 | max |
|---|---|---|---|---|---|---|
| `rigid.force` | NF(b1) | NF(b1) | NF(b1) | F | F | F |
| `rigid.torque` | F | NF(b1) | NF(b1) | NF(b1) | NF(b1) | NF(b1) |
| `rigid.impulse` | NF(b1) | NF(b1) | NF(b1) | NF(b1) | NF(b1) | NF(b1) |
| `rigid.pos` | NF(b1) | NF(b1) | NF(b1) | F | F | F |
| `rigid.linVel` | NF(b1) | NF(b1) | NF(b1) | NF(b1,b2) | F | NF(b1) |
| `rigid.angVel` | NF(b1) | NF(b1) | NF(b1) | NF(b1) | NF(b1) | NF(b1) |
| `rigid.rot` | NF(b1) | NF(b1) | NF(b1) | NF(b1) | NF(b1) | NF(b1) |
| `rigid.friction` | F | F | F | F | F | F |
| `rigid.gravity` | NF(b1,b2,b3) | NF(b1,b2,b3) | NF(b1,b2,b3) | F | F | F |
| `rigid.contactHertz` | F | F | F | F | F | F |
| `rigid.speculativeMargin` | F | F | F | F | F | F |
| `rigid.dt` | NF(b1,b2,b3) | NF(b1,b2,b3) | F | NF(b1,b2,b3) | NF(b1,b2,b3) | NF(b1,b2,b3) |
| `rigid.create_mass` | F | F | F | F | F | NF(b4) |
| `rigid.create_pos` | NF(b4) | NF(b4) | NF(b4) | F | F | F |
| `rigid.create_radius` | F | NF(b1,b2,b3,b4) | F | NF(b1,b3,b4) | NF(b2,b3,b4) | NF(b2,b4) |
| `rigid.sleeping_pos` | NF(b1) | NF(b1) | NF(b1) | F | F | F |
| `par.force` | NF(b1) | NF(b1) | NF(b1) | F | F | F |
| `par.pos` | NF(b1) | NF(b1) | NF(b1) | F | F | F |
| `par.dt` | NF(b1,b2,b3) | NF(b1,b2,b3) | F | NF(b1,b2,b3) | NF(b1,b2,b3) | NF(b1,b2,b3) |
| `joint.restLength` | NF(b1,b2) | NF(b1,b2) | NF(b1,b2) | NF(b1,b2) | NF(b1,b2) | NF(b1,b2) |
| `joint.anchor` | F | F | F | NF(b1,b2) | NF(b1,b2) | NF(b1,b2) |
| `art.fExt` | IDX | IDX | IDX | IDX | IDX | IDX |
| `art.tau` | IDX | IDX | IDX | IDX | IDX | IDX |
| `art.q` | IDX | IDX | IDX | F | F | F |
| `gran.vel` | OVF | OVF | OVF | OVF | OVF | OVF |
| `gran.constructor` | REJ | REJ | REJ | OVF | OVF | OVF |
| `mpm.vel` | NF(mpm) | NF(mpm) | NF(mpm) | NF(mpm) | NF(mpm) | NF(mpm) |
| `mpm.pos` | NF(mpm) | NF(mpm) | NF(mpm) | NF(mpm) | NF(mpm) | NF(mpm) |
| `euler.u` | NF(euler) | NF(euler) | NF(euler) | F | F | NF(euler) |
| `euler.density` | NF(euler) | NF(euler) | NF(euler) | NF(euler) | F | NF(euler) |

Legend: **F** = monitored primary state finite after 5 steps; **NF(...)** = non-finite rigid body (b1 injected, b2 neighbour, b3 distant, b4 created at injection) or subsystem; **IDX** = `IndexDefect`; **OVF** = `OverflowDefect`; **REJ** = `ValueError` from `addGrain` before storing the value. The monitored state is rigid pose/velocity/force/torque, articulation base and q/dq, grain position/velocity, MPM particle position/velocity, and Eulerian u/v/w/p/density. `par.*` uses `stepParallel` with 2 threads; with this few bodies it may take the serial fallback, so Cycle 265 must also test a scene large enough to dispatch workers.

**Findings**
1. OQ-S63-3 reproduces in both precisions. All 9 non-finite articulation cases per precision crashed with `IndexDefect: index -1 not in 0 .. 2` during the first step after injection. Finite huge articulation forces also crashed, on step 2 or 3.
2. Rigid bodies usually do not crash; they corrupt silently. In f64 a NaN force on b1 spread to the touching neighbour b2 within 5 steps. Invalid gravity and invalid `dt` corrupted all three bodies, including the distant one. `dt = -Inf` is currently a silent no-op because `-Inf <= 0`.
3. Granular constructor checks work, but every tested bad value written directly to grain velocity overflowed in the spatial hash. Finite huge grain positions pass the constructor check and crash on the next step.
4. **Snapshots:** every completed injected case saved with `allowPartial` returned `seOk`. Every non-finite case except Eulerian ones failed to reload with `seNonFiniteValue` (78 f64, 85 f32). Eulerian loads returned `seOk` because the partial snapshot omits the Eulerian fluid entirely. The user can therefore save a file that cannot be loaded.
5. **Debug timings:** two debug runs had 2–4 Eulerian cases per precision hit the 3 s alarm; which cases timed out varied between runs. Release completed all 187 runs per precision (4.8 s f64, 4.2 s f32). These debug timeouts show slowdown, not a proven infinite loop.

**Scan cost** (release, 1000 non-contacting spheres, median of 7; 19 scalars per body: pose, rotation, velocities, force, torque):

| Precision | Run | step | `classify` scan | exponent-bit scan |
|---|---|---|---|---|
| f64 | 1 | 0.2908 ms | 0.0471 ms | 0.0061 ms |
| f64 | 2 | 0.4247 ms | 0.0606 ms | 0.0092 ms |
| f32 | 1 | 0.3441 ms | 0.0474 ms | 0.0052 ms |
| f32 | 2 | 0.3380 ms | 0.0462 ms | 0.0052 ms |

The bit test is about 6.6–9.1× cheaper than `classify` here. This scene's step is unusually cheap, so it exaggerates the relative cost: one bit scan was 2.1–2.2 % of a step in f64 and 1.5 % in f32. Use the bit test and measure contact-heavy scenes in Cycle 265.

## Reference engines
Read on 2026-12-28 from the upstream default branches; line numbers refer to those versions.
- **MuJoCo.** [engine_step.c](https://github.com/google-deepmind/mujoco/blob/main/src/engine/engine_step.c): `mj_step` (L105–114) checks positions, then velocities, runs forward dynamics, then checks accelerations. `warnAndReset` (L37–46) records the warning and index and, unless `mjDSBL_AUTORESET` is set, calls `mj_resetData` and restores the warning afterwards. [engine_util_misc.c](https://github.com/google-deepmind/mujoco/blob/main/src/engine/engine_util_misc.c) L2479–2482: `mju_isBad` is NaN or magnitude above `mjMAXVAL`. [mjtype.h](https://github.com/google-deepmind/mujoco/blob/main/include/mujoco/mjtype.h): `mjMAXVAL` is 1e10 (L28, L32); `mjDSBL_AUTORESET` is defined at L74. [engine_forward.c](https://github.com/google-deepmind/mujoco/blob/main/src/engine/engine_forward.c) L689–696: a bad control records `mjWARN_BADCTRL` and zeros all controls.
- **Rapier.** [physics_pipeline/quarantine.rs](https://github.com/dimforge/rapier/blob/master/src/pipeline/physics_pipeline/quarantine.rs) (L1–6, L70–90, L156–167): checks modified bodies at step start and advanced positions at step end; restores a last valid pose when known, zeros dynamics, disables the body and reports it through `Quarantine`.
- **Box2D v3.** [src/body.c](https://github.com/erincatto/box2d/blob/main/src/body.c): `b2CreateBody` checks inputs and returns a null body (L176–184); force, torque and impulse entry points check their arguments (L960–961, L987, L1012, L1047–1048). [src/physics_world.c](https://github.com/erincatto/box2d/blob/main/src/physics_world.c) L1326–1328 rejects a non-finite time step. [src/core.h](https://github.com/erincatto/box2d/blob/main/src/core.h) L153–162: the check logs and returns in every build, and also asserts in debug builds. [src/math_functions.c](https://github.com/erincatto/box2d/blob/main/src/math_functions.c) L10–53 additionally requires rotations to be normalized.
- **Jolt.** [MotionProperties.inl](https://github.com/jrouwe/JoltPhysics/blob/master/Jolt/Physics/Body/MotionProperties.inl) L23–40 asserts that squared velocity is finite, then clamps velocity to a maximum. [PhysicsSystem.cpp](https://github.com/jrouwe/JoltPhysics/blob/master/Jolt/Physics/PhysicsSystem.cpp) L176–183 asserts `inDeltaTime >= 0`. [IssueReporting.h](https://github.com/jrouwe/JoltPhysics/blob/master/Jolt/Core/IssueReporting.h) L24–28: asserts disappear when `JPH_ENABLE_ASSERTS` is off.
- **Bullet.** [btRigidBody.cpp](https://github.com/bulletphysics/bullet3/blob/master/src/BulletDynamics/Dynamics/btRigidBody.cpp) L226–235: `setMassProps` takes the reciprocal without a finite check. [btDiscreteDynamicsWorld.cpp](https://github.com/bulletphysics/bullet3/blob/master/src/BulletDynamics/Dynamics/btDiscreteDynamicsWorld.cpp) L382–437 caps substeps at `maxSubSteps`; L452–480 runs a single step without a finite-state check. Neither file contained an isnan/isfinite check. Bullet users report the resulting spread; see [Issue #2668](https://github.com/bulletphysics/bullet3/issues/2668).

**Takeaway:** run checks in release builds too (Box2D, Rapier, MuJoCo). Do not copy MuJoCo's whole-world reset: losing the simulation is surprising for a deterministic game/engine, and its 1e10 limit is too small for some material constants (the granular probe uses Young's modulus 7e10). Reject bad inputs before advancing, and report the exact field.

## Cartograph search
Linked `.cartograph/` already present. The only department is **woodworking**; read its `DEPARTMENT.md` (furniture / small-shop woodworking), which does not apply. Searched all **58** `widget.json` files under `.cartograph/library/` for "input validation" (0), "non-finite" (0), "shard" (0), "finite" (2: aerodynamics "finite-wing", marine hydro), "nan" (matching metadata: binary codec, SNH-XPBD), "codec" (binary codec), and "checksum" (0). Also searched widget `src/` for finite-check helpers. All candidates below are Nim.

| Widget | Nim | Fit |
|---|---|---|
| `universal-binary-codec-nim` v1.0.0 | Yes, installed | NaN/Inf rejection only inside the binary reader, as a sticky error. Keep for snapshot decoding; not a world validator. |
| `universal-spatial-hash3d-nim` v1.1.0 | Yes, installed | Contains the granular overflow (`hashCell`, `rebuild`). Candidate patch: wrapping multiply in `hashCell` plus a safe conversion check, preserving finite in-range results. |
| `universal-quat3d-nim` v1.0.0 | Yes, installed | Finite checks are private; normalization hides non-finite input. Not sufficient alone. |
| `universal-rigid-rotation-nim` | Yes | Exports a quaternion-specific `isFinite`; too narrow and uses its own types. |
| `universal-featherstone-aba-nim` v1.2.0 | Yes, installed | Reads articulation `fExt`; no need to change it if the world validates first. |
| `universal-dynamic-bvh3d-nim`, `universal-aabb3d-nim`, `universal-contact-manifold3d-nim`, `universal-gjk-epa3d-nim` | Yes | Collision infrastructure; collision fallback stays valid, no dedicated input validation. |
| `universal-fp-state-hash-nim` | Yes, installed | Reuse existing `worldStateHash` to prove rejection leaves state unchanged. |
| `universal-curve-validation-nim` | Yes, installed | Curve comparison and convergence; no fit. |
| `universal-parallel-test-runner-nim` | Yes, installed | Run the new tests through parallel `nimble test`; no change needed. |

**Conclusion:** no generic finite-validation widget exists. Plan a new `universal-finite-check-nim` widget (widgets cannot import other widgets, so keep it to scalars and open arrays): `isFiniteBits[T]`, `firstBad` over `openArray[T]`, optional magnitude bound. Engine wrappers in `src/` import it from `cg/`; do not edit `.cartograph/library`. If the widget turns out too trivial at spec freeze, keep the scalar helper in `math/scalar.nim` instead.

## Draft API and behavior
```nim
type
  NumericalPhase* = enum npPreStep, npPostStep, npApi
  NumericalFault* = enum nfNone, nfNonFinite, nfOutOfRange
  NumericalPolicy* = enum
    npStrict       ## default: reject with catchable NumericalError
    npSkipReported ## reject by skipping the step and storing the diagnostic
    npLegacyOff    ## opt-out, current behaviour

  NumericalDiagnostic* = object
    fault*: NumericalFault
    phase*: NumericalPhase
    subsystem*: NumericalSubsystem   ## nsTime, nsConfig, nsBody, nsJoint, nsArticulation, nsGranular, nsMpm, nsEulerian, ...
    index*, subIndex*: int32         ## deterministic first offender
    handle*: uint64                  ## packed body handle where applicable
    field*: NumericalField           ## enum; names rendered only by describe()

  NumericalError* = object of ValueError
    diagnostic*: NumericalDiagnostic

func checkWorldFinite*[T](w: PhysicsWorld[T]; dt: T): NumericalDiagnostic
proc tryStep*[T](w: var PhysicsWorld[T]; dt: T): NumericalDiagnostic  ## never raises for numerical faults
proc tryStepParallel*[T](...) : NumericalDiagnostic
```
- **Policy storage:** keep the policy and last diagnostic on `PhysicsWorld` as process configuration, excluded from the snapshot format and state hash. Restoring a valid checkpoint clears a latched post-step fault. Adding the field to `SolverConfig` is possible but would need a snapshot decision; prefer a separate world field.
- **Pre-step:** both `step` and `stepParallel` check `dt` first, then scan in a fixed order: config → bodies (including sleeping, static and kinematic) → live joints → articulations → granular → MPM → Eulerian. On failure, return/raise before touching `lastBrokenJoints`, broad phase, contacts or forces. The only change is the diagnostic. The caller may correct the reported field and retry.
- **dt:** finite `dt <= 0` keeps the existing no-op. `-Inf` is rejected rather than treated as a no-op. NaN and +Inf are rejected.
- **Fields:** rigid pos, rot (finite and non-zero), linVel, angVel, force, torque, inverse mass/inertia, friction, restitution, damping, gravity scale; convex shape dimensions (finite, non-negative). Config: every float field of `SolverConfig`. Live joints: anchors, axes, rest length, motor and limit parameters. Articulations: base, q, dq, tau, fExt. Granular: pos, vel, omega, with `|pos / cell| < 1e9` matching the snapshot decoder. MPM: particle pos, vel, C, F. Eulerian: u, v, w, density, temperature. Cycle 265 decides coverage of rods, mooring, EM, aero, vehicles, orbital, marine, propulsion and fracture; target is primary state of every active subsystem, with any exception listed explicitly.
- **Huge finite values:** default check is finiteness only, plus the granular cell-index bound and domain signs. Do not clamp valid values, because that changes physics. Offer an optional configurable magnitude limit; freeze any additional default bound only after the Cycle 265 sweep across scales (including orbital scenes).
- **Setters:** `createBody` and the other body creators reject invalid definitions before allocating; `applyForce`, `applyTorque` and `applyImpulse` reject invalid arguments before waking the body or changing its state.
- **Post-step:** scan primary state after `finishStepPostSolve`. If the step generated a non-finite value from finite inputs, latch an `npPostStep` diagnostic and raise `NumericalError` (`tryStep` returns it). Further steps refuse until the caller restores a checkpoint or repairs the world and explicitly clears the fault. Do not take a snapshot on every step by default. Cycle 265 measures the cost of an opt-in automatic rollback.
- **Defense in depth:** in `collideBoxBox`, if no face axis was selected return an empty manifold, so direct callers cannot hit the IndexDefect. Make the spatial hash safe for out-of-range cells as well; prefer rejection at the world boundary so the user still sees a diagnostic.
- **Callbacks:** validate values returned by user wind and pair-friction callbacks at the point of use, or rely on the post-step check; decide in Cycle 265.

## Draft gates (all f64 + f32, parallel `nimble test`)
- **S67-1 end-to-end rejection:** through `step()` and `stepParallel()`, inject NaN, +Inf and −Inf into every covered field family. Each call raises `NumericalError` with the correct subsystem, index and field; `tryStep` returns the same diagnostic. Serialized bytes and `worldStateHash` before and after the rejected call are identical.
- **S67-2 retry and recovery:** after correcting the field, the retried step and 20 following steps are bit-identical to a control world that never received the bad value.
- **S67-3 original defect:** NaN `articulations[].fExt` and the same on `tau` and `q` no longer raise `IndexDefect`; direct `collideBoxBox` with NaN returns no contact.
- **S67-4 adversarial sweep:** seeded sweep over field × axis × value {NaN, +Inf, −Inf, 0, −0, smallest subnormal, ±1e6, ±1e20, ±1e30, ±max finite} × solve orders × sleeping on/off × serial/parallel (parallel scene above the worker threshold), 5 steps each. No IndexDefect, OverflowDefect, RangeDefect or signal; each case either advances with finite state or reports a diagnostic. Include legitimate large finite values (e.g. Young's modulus 2.1e11 and a 1e6 m orbital-scale coordinate) that must still run.
- **S67-5 post-step overflow:** finite values whose product overflows (e.g. large velocity and `dt`) latch an `npPostStep` fault; restoring a saved checkpoint clears it and replays bit-exactly.
- **S67-6 atomic API checks:** invalid body creation and invalid force/torque/impulse leave body count, BVH, sleep state and velocities unchanged.
- **S67-7 compatibility and determinism:** valid scenes, including empty granular systems and existing golden hashes, give bit-identical results to the Slice 66 baseline; serial == `stepParallel` for both valid runs and reported diagnostics. A non-finite planted control must fail the checker.
- **S67-8 performance and allocations:** 0 steady-state allocations per valid step; validation overhead ≤ 5 % on a representative contact scene and ≤ 10 % on the 1000-sphere near-empty scene (thresholds to confirm in Cycle 265). The particle subsystem scan is linear.
- **S67-9 packaging:** `nimble install` and external import of the new API; Cartograph widget checks, with no duplicate implementations.

## Next
- **Cycle 265 (Slot 1, probes):** inventory primary state and sentinel values in the remaining subsystems (rods, mooring, EM, aero, vehicles, orbital, marine, propulsion, fracture) and static meshes/height fields/compounds; probe their non-finite behavior and user callbacks. Extend the parallel probe to a worker-dispatching scene. Measure pre- and post-step scan cost and snapshot cost on contact-heavy rigid, granular, MPM and Eulerian scenes. Grep tests for existing expectations that non-finite or extreme values are accepted.
- **Cycle 266 (Slot 2, spec freeze):** freeze the exact field list, enums, error semantics, policy defaults, magnitude bounds, widget scope and gates S67-1..9; list test amendments and snapshot/hash exclusions.
