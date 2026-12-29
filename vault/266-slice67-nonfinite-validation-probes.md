# 266 — Slice 67 Probes: World-Wide Non-Finite Validation, Subsystem Coverage and Crash Fallbacks

**Cycle 265 (Slot 1 — Probe wake, Build Slice 67, Odd Hardening Track).** Baseline: commit c325dea. No changes to src/, cg/ or the Cartograph library.

## Setup

All results below are release builds (Nim 2.4.4, Linux) in f64 and f32, unless stated otherwise.
- vault/prototypes/cycle265_inventory.nim and cycle265_fixtures.nim: reflective inventory of valid worlds, initially and after 20 steps.
- vault/prototypes/cycle265_finite_check.nim and cycle265_validate.nim: prototype finite checks and guarded serial/parallel steps.
- vault/prototypes/cycle265_original_guarded.nim: the 180 Cycle 264 cases through the guarded wrapper.
- vault/prototypes/cycle265_subsystems_probe.nim: remaining subsystems, geometry, callbacks and a worker-dispatching parallel scene.
- vault/prototypes/cycle265_bench.nim: timings, allocations and finite-scene hashes.
- vault/prototypes/cycle265_recovery_probe.nim and cycle265_chain_probe.nim: error policies, recovery, scales, direct collision/hash calls and long articulation chains.
- vault/prototypes/cycle265_defensive_fixes.patch: defensive fixes, applied and built only in an isolated copy of the source tree.

Raw output is saved alongside them as vault/prototypes/cycle265_*.release.txt. Build from the repository root:
nim c -d:release --mm:arc --hints:off --nimcache:build/c265/cache -o:build/c265/probe vault/prototypes/cycle265_bench.nim
Add -d:f32 for float32 and -d:nimAllocStats for allocation counts.

## Inventory and sentinel values

The f64 inventory covered 19 scenes (including an empty world), recording 1,208 distinct floating-point field paths before and after 20 steps. None of those control scenes contained a non-finite value in the inventoried fields. An additional f32 inventory of the small granular scene also found none.

| Subsystem | Proposed coverage | Exclusions / notes |
|---|---|---|
| Rods | pos, vel, rot, angVel; pre-step prevPos, prevRot, extForce, extTorque, attachments | Fixed nodes use zero inverse mass, which is valid. |
| Mooring | active lines: pos, vel; pre-step extForce, lineType, environment | dampingBA = -0.05 is a valid convention in the existing ocean fixture; do not add a blanket sign check. |
| EM | uniform B/E, charged particles; pre-step dipoles, conductors, sheets, loops, segments | Charge-to-mass 1.75882001076e11 appears in existing test_slice44 tests; preserve large physical constants. |
| Aero | active attachments: Wagner history, omega; pre-step rho, groundY, incidence, controlDeflection, polar | groundY defaults to -1e9, a finite value. lastThrust/lastTorque are telemetry (see callbacks). |
| Vehicles | wheel states; pre-step wheels, axles, controls | Vehicle scratch arrays are overwritten during a substep. |
| Orbital | pre-step centrals, spacecraft, nbodyG, nbodyEps, nbodyTheta; body state covers spacecraft motion | Keep physical constants such as mu = 1.327e20. |
| Marine | Prony states; pre-step added mass, Morison parameters, environment, steep waves | Check environment only when marine bodies exist. |
| Propulsion | propeller rps; pre-step command, position, axis; rudders and hulls | The probe injected propeller speed; rudder and hull checks were not separately injected. |
| Fracture | active entries: description, including fragment/polyhedron geometry | Fragment bodies are normal world bodies and are checked as such. |
| Static meshes, height fields, compounds | Check at registration; compounds also checked before each step in this probe | Public geometry remains writable. Choose a version counter or explicit revalidation API for later edits. |

**Sentinels confirmed:**
- Empty granular system: after computing its timestep, dtDem = +Inf in both precisions. The explicit validator accepted that world. Exclude dtDem and BVH/contact scratch from whole-world scans.
- Friction callback returns a finite negative value to mean "use the default friction" (dynamics/solver.nim:113–115). Preserve that sentinel; reject only non-finite callback returns.
- Zero and negative finite dt remain no-ops; -Inf and NaN are rejected.
- In Nim, high(float64) and high(float32) are +Inf. New tests for the largest finite value must use 1.7976931348623157e308 and 3.4028234663852886e38.
- Granular Young's modulus 7e10 and other large material constants are legitimate.

## Defensive fixes and the original 180 cases

The patch returns an empty manifold from collideBoxBox when no face axis was selected. In universal-spatial-hash3d-nim, conversion to a cell coordinate now maps NaN to 0 and saturates out-of-range coordinates, while leaving every previously convertible coordinate unchanged. Hash multiplication uses wrapping unsigned arithmetic, which gives the same bits whenever the old signed multiplication did not overflow. Query spans that are negative, non-finite or >= 1000 use a quadratic fallback instead of an unbounded neighbor loop. Negative finite spans previously became a span of 1; the 32-bit branch of cellCoord was not tested.

Run each variant on the same 180 injected cases per precision:

| Outcome across both precisions | f64 | f32 |
|---|---|---|
| Baseline: non-finite / crashes / constructor rejections / finite | 86 / 24 / 3 / 67 | 94 / 24 / 3 / 59 |
| Defensive fixes only: non-finite / crashes / constructor rejections / finite | 104 / 0 / 3 / 73 | 112 / 0 / 3 / 65 |

The 24 baseline crashes per precision remain 15 IndexDefect and 9 OverflowDefect.

| Outcome of those 24 crashing cases | f64 | f32 |
|---|---|---|
| Defensive fixes only | 18 non-finite, 6 finite, 0 crashes | same |
| World validation only | 15 pre-step reports, 1 post-step report, **8 remaining crashes** | 15 pre-step reports, 3 post-step reports, **6 remaining crashes** |
| World validation + defensive fixes | 15 pre-step reports, 9 post-step reports, 0 crashes | same |

The remaining crashes under validation alone start from finite but huge articulation forces/torques or grain velocities, which fail during the step. **Both layers are required.**

Across all 180 guarded cases with defensive fixes, each precision gave 87 pre-step reports, plus 40 (f64) or 48 (f32) post-step reports, 3 constructor rejections, and 50 (f64) or 42 (f32) finite runs. No monitored state ended non-finite without a report. In each precision, all 87 pre-step rejections left serialized bytes and worldStateHash unchanged. Non-finite body masses on creation (3 cases per precision) still pass the step-level check because creation converts them to zero inverse mass; this confirms that createBody itself must reject invalid mass.

Defensive fixes alone changed none of the recorded output lines for the other 163 rows (156 non-crashing injections + 7 controls) in either precision.

## Remaining subsystems

39 injection fields/entry points × 6 values, plus one zero-quaternion case: **235 injected cases per precision**, each run live and guarded in separate forked children with a 5 s alarm.

| Outcome | f64 live | f64 guarded | f64 guarded + fixes | f32 live | f32 guarded | f32 guarded + fixes |
|---|---:|---:|---:|---:|---:|---:|
| Reported before step | — | 145 | 145 | — | 145 | 145 |
| Reported after step | — | 21 | 23 | — | 23 | 25 |
| Finished with observed non-finite state, unreported | 165 | 6 | 6 | 171 | 10 | 10 |
| Finished finite, unreported | 61 | 59 | 59 | 55 | 53 | 53 |
| Crash | 5 | 2 | 0 | 5 | 2 | 0 |
| Timeout | 4 | 2 | 2 | 4 | 2 | 2 |

- **Limitation of the "max" injection:** the default subsystem sweep labels one value "max" but takes Nim's high(float32/float64), which is +Inf. Those 39 cases therefore duplicate +Inf and must not be read as tests of the largest finite value. The original 180-case sweep used the true largest finite values. A supplementary run with -d:trueMaxFinite is reported below.
- All 145 pre-step rejections per precision left serialized state and hash unchanged. All 124 retries after restoring the original field succeeded in each precision.
- The only new crash family was granular radius: OverflowDefect for NaN, +Inf, 1e20, 1e30 and the second +Inf labeled "max". The guarded validator rejects the non-finite ones; the defensive hash fix plus post-step report handles 1e20 and 1e30.
- **Parallel scene:** 512 dynamic boxes in separate stacks plus a static ground, 4 worker threads. In the f64 control step, the friction callback ran 512 times, 384 of them on worker threads, for both live and guarded runs. In f32 the guarded control made 368 worker callbacks out of 512 (384 live), with the same final hash. A rejected pre-step call made 0 callbacks. A separate parity test with 256 pairs planted two faults per trial: serial and parallel diagnostics matched in 12/12 trials, in both precisions.
- **Large dt:** on that parallel scene, dt = 1e20 and 1e30 timed out after 5 s even with validation. On live src, +Inf and maximum finite dt also timed out; validation rejects those two. The cause of the timeout was not profiled.

- **Supplementary true maximum finite values:** 39 fields/entry points per precision, saved in vault/prototypes/cycle265_subsystems.release.txt. Results were identical in f64 and f32. Live: 20 non-finite, 17 finite, 1 OverflowDefect (granular radius), 1 timeout (parallel dt). Guarded without fixes: 17 post-step reports, 17 finite, 3 unreported aero telemetry cases, the same crash and the same timeout. Guarded with fixes: 18 post-step reports and no crashes. Aero telemetry also included lastVi in the f64 maximum omega case.

## Callbacks

- Non-finite wind left rigid-body state finite in the tested aero scene, while storing non-finite aero lastThrust and lastTorque. The primary-state post-scan therefore did not report it.
- Friction callback NaN and -Inf fall through to the default friction because the comparison >= 0 is false. +Inf is stored as the contact friction; the recovery probe observed a non-finite solver contact, while body state remained finite.
- A wrapper around each callback recorded the bad return at the point of use, in both precisions. The test wrapper used serial stepping for its flag. Production parallel narrow phase must record callback faults per worker or with atomics, then choose a deterministic offender.
- **Decision:** validate wind and friction callbacks where their results are consumed, latch an npCallback fault, and report it after the step. Preserve finite negative friction as the existing sentinel. Do not rely only on the primary-state scan.

## Error API and recovery

Reference sources recorded in Note 265:
- **MuJoCo**, [engine_step.c](https://github.com/google-deepmind/mujoco/blob/main/src/engine/engine_step.c): bad position, velocity or acceleration records a warning and by default resets the whole mjData; mjDSBL_AUTORESET disables the reset.
- **Jolt**, [MotionProperties.inl](https://github.com/jrouwe/JoltPhysics/blob/master/Jolt/Physics/Body/MotionProperties.inl): asserts that squared velocity is finite and clamps velocity to a maximum. [PhysicsSystem.cpp](https://github.com/jrouwe/JoltPhysics/blob/master/Jolt/Physics/PhysicsSystem.cpp) asserts inDeltaTime >= 0.
- **Rapier**, [quarantine.rs](https://github.com/dimforge/rapier/blob/master/src/pipeline/physics_pipeline/quarantine.rs): restores a last valid pose when known, zeros dynamics, disables the body and reports it.
- **Box2D**, [core.h](https://github.com/erincatto/box2d/blob/main/src/core.h): invalid input is logged and the function returns; the debug assertion is additional.

| Option | Prototype result | Decision |
|---|---|---|
| Strict exception | NumericalError carries the diagnostic; world unchanged on pre-step rejection | **Default.** |
| Result-returning step | try-style wrapper returned the identical diagnostic without raising | Provide as tryStep / tryStepParallel; loop implementations can use it without exceptions. |
| Whole-world reset | Not prototyped; MuJoCo resets the entire simulation | Do not adopt as default. |
| Per-body quarantine | Restoring one body's stored pose and making it static cleared the fault; needs extra saved poses and a policy for every subsystem | Defer. |
| Opt-in rollback | Post-step overflow latched; checkpoint and in-memory copy both restored identical bytes and replayed identically in f64/f32 | Optional, never on every step by default. |

The prototype reports static field names through cstring, so a successful scan allocates nothing. Cycle 266 can freeze the enum version from Note 265 or keep static names.

**Atomic API prototype:** 6 invalid force/mass attempts per precision were all rejected with unchanged serialized state, and a subsequent valid force was applied. Torque and impulse setters were not separately prototyped; apply the same pre-mutation checks.

**Orbital and magnitude sweep:** 5 guarded steps succeeded in both precisions for radius/μ pairs (1e6, 1e8), (6.771e6, 3.986e14) and (1.496e11, 1.327e20). A global 1e10 magnitude bound would reject the last two. **Keep finiteness as the default, with the granular cell bound; no global magnitude limit.**

## Long articulation chains

A probe of the historical OQ-S63-5 case dropped 16-, 32- and 64-link collidable chains under default solver settings. Every chain became non-finite from finite inputs: f64 at steps 30, 21 and 17; f32 at steps 38, 21 and 17. In f32 the baseline raised IndexDefect in all three chains. With defensive fixes, all three f32 chains instead ended in a latched post-step report. Validation makes the failure visible but does not make these chains physically stable.

## Performance

Two independent release runs (--mm:arc). Each value is the median of 7 rounds, alternating the order of baseline and guarded steps. Absolute times are from run 1. Negative end-to-end percentages are within measurement noise.

### f64

| Scene | Size | Step ms | Pre ms | Post ms | Pre+post % (run 1 / 2) | Guarded step % (run 1 / 2) |
|---|---|---:|---:|---:|---:|---:|
| empty | bodies=0,cachedContacts=0/0,events=0 | 0.00019 | 0.00002 | 0.00002 | 22.66 / 23.70 | 27.85 / 43.27 |
| spheres1000 | bodies=1000,cachedContacts=0/0,events=0 | 0.26059 | 0.01030 | 0.00593 | 6.23 / 8.65 | 6.71 / 11.05 |
| contacts256 | bodies=257,cachedContacts=0/2356,events=758 | 5.62624 | 0.00250 | 0.00155 | 0.07 / 0.07 | -0.20 / 0.46 |
| gran64 | grains=64 | 0.01726 | 0.00057 | 0.00043 | 5.79 / 5.63 | 5.18 / 20.22 |
| gran512 | grains=512 | 0.93917 | 0.00531 | 0.00368 | 0.96 / 1.02 | -3.77 / -0.25 |
| mpm216 | particles=216 | 1.12335 | 0.00158 | 0.00153 | 0.28 / 0.28 | 0.81 / -0.32 |
| mpm1728 | particles=1728 | 8.60360 | 0.01204 | 0.01206 | 0.28 / 0.28 | 0.45 / -0.22 |
| euler16 | cells=4096 | 46.08018 | 0.01456 | 0.01412 | 0.06 / 0.06 | -0.33 / 0.63 |
| euler32 | cells=32768 | 358.85394 | 0.12525 | 0.11603 | 0.07 / 0.07 | 0.08 / -0.75 |
| terrain257 | heights=66049,triangles=131072 | 0.00572 | 0.11075 | 0.00005 | 1938.39 / 1718.51 | 2136.86 / 1733.00 |
| ocean | bodies=1,cachedContacts=0/0,events=0 | 2.95121 | 0.00040 | 0.00018 | 0.02 / 0.02 | 0.35 / -1.63 |

### f32

| Scene | Size | Step ms | Pre ms | Post ms | Pre+post % (run 1 / 2) | Guarded step % (run 1 / 2) |
|---|---|---:|---:|---:|---:|---:|
| empty | bodies=0,cachedContacts=0/0,events=0 | 0.00019 | 0.00002 | 0.00002 | 22.47 / 24.65 | 25.66 / 26.97 |
| spheres1000 | bodies=1000,cachedContacts=0/0,events=0 | 0.30965 | 0.00931 | 0.00525 | 4.70 / 5.07 | 7.93 / 14.81 |
| contacts256 | bodies=257,cachedContacts=0/2353,events=807 | 5.31485 | 0.00233 | 0.00135 | 0.07 / 0.07 | 0.19 / -2.00 |
| gran64 | grains=64 | 0.01808 | 0.00053 | 0.00039 | 5.05 / 5.36 | 4.25 / 4.63 |
| gran512 | grains=512 | 0.69993 | 0.00381 | 0.00271 | 0.93 / 0.94 | 0.86 / 6.53 |
| mpm216 | particles=216 | 1.02452 | 0.00144 | 0.00142 | 0.28 / 0.28 | 0.31 / 2.53 |
| mpm1728 | particles=1728 | 7.61342 | 0.01142 | 0.01135 | 0.30 / 0.31 | 1.73 / 1.66 |
| euler16 | cells=4096 | 40.74467 | 0.01397 | 0.01391 | 0.07 / 0.07 | 0.67 / 0.36 |
| euler32 | cells=32768 | 276.81505 | 0.11154 | 0.10776 | 0.08 / 0.08 | 0.34 / 1.05 |
| terrain257 | heights=66049,triangles=131072 | 0.00552 | 0.09050 | 0.00004 | 1640.97 / 1767.66 | 1602.66 / 1657.69 |
| ocean | bodies=1,cachedContacts=0/0,events=0 | 2.39008 | 0.00043 | 0.00019 | 0.03 / 0.03 | -0.46 / -0.84 |

- The contact-heavy scene easily meets 5 %: scans cost 0.07 % in both precisions. Larger granular, MPM and Eulerian scenes also cost about 1 % or less.
- **The 1000-sphere scene does not reliably meet 10 % end to end.** Isolated scans were 4.70–8.65 %, but measured guarded steps were 6.71–14.81 % slower. Those spheres do not collide, so the physics step itself is cheap. Small granular scenes are also relatively expensive (gran64 scans 5.05–5.79 %).
- **Static geometry must be validated at registration.** Rescanning 66,049 heights and the corresponding mesh turned a 0.00572 ms f64 terrain step into 0.12786 ms. Without per-step static checks, the f64 run 1 guarded step took 0.00472 ms; f32 run 1 took 0.00535 ms versus 0.00552 ms baseline.
- From MPM 216 to 1728 particles (8×), f64 pre-scan time rose from 0.00158 to 0.01204 ms (7.6×). From 4096 to 32768 Eulerian cells (8×), it rose from 0.01456 to 0.12525 ms (8.6×).
- Over 10 measured steps, scans allocated 0 times in both precisions. Guarded and baseline allocation counts were equal in all 8 measured scenes: 0 everywhere except gran64, where both allocated 68. Ten MPM checkpoint saves allocated 80 times.

### Rollback cost (ms, run 1)

| Scene | f64 save | f64 restore | f64 save+restore / step | f64 copy | f32 save | f32 restore | f32 copy |
|---|---:|---:|---:|---:|---:|---:|---:|
| empty | 0.0009 | 0.0038 | 24.89× | 0.0023 | 0.0008 | 0.0032 | 0.0020 |
| spheres1000 | 1.8005 | 1.6816 | 13.36× | 0.0779 | 0.6754 | 1.3515 | 0.0584 |
| contacts256 | 6.5244 | 3.9800 | 1.87× | 0.3717 | 3.4934 | 2.5192 | 0.1934 |
| gran64 | 0.0341 | 7.3621 | 428.52× | 0.0042 | 0.0130 | 7.3299 | 0.0046 |
| gran512 | 0.3742 | 8.0850 | 9.01× | 0.0391 | 0.1362 | 7.7593 | 0.0129 |
| mpm216 | 0.2802 | 0.2293 | 0.45× | 0.0424 | 0.0964 | 0.1474 | 0.0175 |
| mpm1728 | 1.9252 | 1.2081 | 0.36× | 0.0994 | 0.5972 | 0.6958 | 0.0359 |
| euler16 | 0.0117 | 0.0229 | 0.00× | 0.1683 | 0.0091 | 0.0170 | 0.0995 |
| euler32 | 0.0121 | 0.0250 | 0.00× | 1.3334 | 0.0093 | 0.0240 | 0.6565 |
| terrain257 | 34.1766 | 24.2201 | 10209.20× | 1.2029 | 15.4919 | 16.3013 | 0.5675 |
| ocean | 0.0569 | 0.0447 | 0.03× | 0.0054 | 0.0204 | 0.0268 | 0.0046 |

Checkpoint saving and restoring are too expensive to do on every step. Eulerian worlds refuse strict checkpoint saves with seUnsupportedActiveSubsystem. Saves with allowPartial = true succeeded, but the partial checkpoint was only 229 bytes in f64 and 185 bytes in f32 for both grid sizes, because it omits the fluid; those timings are omitted from the table. An in-memory copy is cheaper, but it was timed separately and would still add substantial cost every step. Granular restore took about 7.3–8.1 ms even for 64 grains; the cause was not profiled.

## Determinism

20 finite scenes ran for 12 steps in each precision. World/snapshot digests were identical between baseline and defensive-fix builds, and within each build the guarded and parallel runs matched the baseline run. The 19 control scenes in the subsystem sweep also had identical live and guarded hashes. Direct calls on 2,000 finite box pairs (1,134 contacts) and a 501-point spatial-hash query (66 pairs) produced identical hashes before and after the defensive fixes, in both precisions.

## Cartograph

.cartograph/ was already linked; departments/ and library/ are both present, so no relinking was needed. The library still has **58** current widget manifests (excluding history). No generic finite-check widget was found. Local helpers exist in universal-rigid-rotation-nim, universal-pbf-fluid3d-nim, universal-rotational-ccd3d-nim, universal-curve-validation-nim and universal-quat3d-nim; the exported candidates are specific to quaternion or PBF vector types. The library was not edited.

## Existing tests

Searched the 71 files in tests/. No existing test was found that asserts a world step must accept non-finite state. Most existing non-finite cases already expect rejection, for example snapshot decoders (tests/test_slice63_snapshot_wave3.nim:558–561, tests/test_slice65_snapshot_wave4.nim:585–605), grain creation (tests/test_slice64_granular_dem.nim:372), and marine waves (tests/test_slice60_steep_waves.nim:499–503).

Compatibility points to preserve:
- tests/test_slice8_parallel_and_stack_epa.nim:85 and :99 construct BodyDef without rot. Body creation currently converts the zero quaternion to identity, storing a valid quaternion. Keep that creation default; reject a zero quaternion only if it is written directly into stored body state.
- tests/test_slice47_shadow_dedup_wave2.nim:136–140 asserts that low-level quaternion normalization turns NaN, Inf and zero quaternions into identity. Keep the low-level math behavior and enforce validation at the world API.
- Preserve negative finite mooring damping: tests/test_slice56_mooring_cables.nim:592 and tests/test_slice57_snapshot_subsystems.nim:131.
- Preserve large EM charge-to-mass values (tests/test_slice44_electromagnetics3d.nim:398).
- tests/test_slice63_snapshot_wave3.nim:460–466 disables colliders on long articulation chains to avoid OQ-S63-5. That workaround remains valid for snapshot tests; add a separate test that a collidable chain reports a numerical fault instead of crashing.

The full existing test suite was not run against the prototype.

## Recommendations for the Cycle 266 spec freeze

1. **Both defensive fixes and world checks.** Adopt the collideBoxBox empty-manifold fallback and safe spatial-hash conversion as a new version of the local Cartograph spatial-hash widget. Neither layer alone eliminated every crash.
2. **Default strict catchable NumericalError**, implemented by deriving from ValueError; provide tryStep and tryStepParallel returning the same diagnostic. Keep npSkipReported and an explicit npLegacyOff. No automatic reset, clamping or per-body quarantine in Slice 67.
3. **Post-step faults latch** until a valid checkpoint is restored or the caller repairs the state and clears the fault. Rollback stays opt-in; partial Eulerian checkpoints cannot restore fluid.
4. **Validate static meshes and height fields at registration**, and define how later edits to public geometry are revalidated. Compounds can follow the same rule.
5. **Validate body creation and setters atomically**, including mass, and validate callback results where they are consumed.
6. **Include aero lastVi/lastThrust/lastTorque in the post-step scan**, or explicitly document them as telemetry. Add post-step coverage for orbital spacecraft/propellant and decide on derived orbital tree data.
7. **No global magnitude bound.** Retain the granular cell-index bound. Decide separately whether to add a limit on substeps or time step after investigating the huge-dt parallel timeout.
8. **Performance gate:** retain 0 added allocations and ≤ 5 % on the contact scene. For 1000 free spheres, first optimize the rigid scan (for example, fuse the body checks into one pass). If that is insufficient, report absolute nanoseconds per body and use a 15 % end-to-end ceiling, based on these measurements, rather than claiming 10 % was met.
9. **Widget:** retain universal-finite-check-nim with isFiniteBits, firstBad and withinBound. The spatial-hash widget keeps its own local conversion because widgets cannot import other widgets.
10. Use the true largest finite literals in S67-4, never high(float32) or high(float64).

## Open questions

- **OQ-S67-1:** why do finite huge time steps (1e20, 1e30, maximum finite) time out in the parallel scene, and should dt have a work bound?
- **OQ-S67-2:** how should edits to already registered public static geometry be revalidated without rescanning every step?
- **OQ-S67-3:** should non-finite derived values (aero telemetry, orbital Barnes–Hut tree) be fatal or recorded only as warnings?
- **OQ-S67-4:** can fused rigid-body scanning bring 1000 free spheres below 10 % end-to-end overhead?
- **OQ-S67-5:** granular checkpoint restore took over 7 ms even for 64 grains; profile it separately from this slice.
