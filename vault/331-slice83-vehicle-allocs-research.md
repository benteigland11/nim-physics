# 331 — Slice 83 research (Cycle 328, Slot 0, Odd Hardening Track): vehicle steady-state allocations and a fail-closed allocation regression gate

Date: 2026-12-31 (from 15:39 EST). Base: `main` at 791d5c5. Publisher status was checked before this wake: remote main 756745c contains the last verified commit, no live test run, last nightly push 2026-12-31T01:47 EST (<26 h). Nothing was pushed and no full suite was run.

## 1. Question
Selected the explicitly marked **Top priority for Slice 83** in the Hardening & Usability Backlog: **OQ-S82-8**. `vehicle_world` was 0 allocs/step at Slice 50 (Note 200); Note 330 recorded 32/step for `vehicle_world` and 48/step for `vehicle_drivetrain`. Where do these allocations come from, can they be removed without changing a single bit of the simulation, and why did the default test suite not catch them?

OQ-S82-9 (tire widget validation races on `nimble.paths`) and OQ-S82-10 (aero widget check-in warning) remain open and are outside this slice, except that the tire widget check-in must respect OQ-S82-9.

## 2. Findings

### 2.1 Root cause
- Every traced simulation allocation occurs in `stepRelaxationAndWheelSpin` of `cg/universal_vehicle_tire3d_nim/src/vehicle_tire3d_lib.nim`. The nested `func overload(fx, fy: T): T` at lines 229–231 captures `clampEllipse`, `dx` and `dy`. The generated C declares `N_CLOSURE(NF, overload_…)` and an environment struct `tyObject_Env_vehicle_tire3d_libdotnim_stepRelaxationAndWheelSpin___…` deriving from `RootObj`, allocated on the heap.
- The closure was added by **eec84ca** (2026-12-30, "Keep low-speed tire damping inside the friction ellipse (vehicle-tire3d 1.0.1)", merged through PR #1 from `fix-low-speed-tyre-grip`). The tire source history after Slice 50 (a1bb878) contains only that commit and Slice 82's 569d9c9 (spin compliance). The earlier change also strengthened the tire physics; that behavior must be retained.
- Slice 82 did not add a second allocation source. Its drivetrain pass 3a (world_drivetrain.nim:223) predicts each driven wheel with the same tire function, in addition to the final wheel update (world.nim:5617). Hence the extra allocations are the same closure.
- All measured allocations were freed within the measured window (allocations = deallocations). This is transient churn, not a leak; a leak or RSS check would not reveal it.

### 2.2 Why the regression went unnoticed
1. `tests/test_slice50_vehicle_dynamics.nim` lines 565–571 check allocations only under `when defined(nimAllocStats)`. That test has no sibling `.nims` file enabling the flag. Other tests do enable it, e.g. `tests/test_slice78_thermal.nims`.
2. `tests/test_slice82_drivetrain.nims` sets only `opt=speed` and `threads=on`.
3. `universal-bench-stats-nim` `measureAllocDelta` returns zeros when compiled without `nimAllocStats`, and afterward prints/parses a string representation of the counters. The diagnostic trace recorded that extra string allocation outside the measured step.
4. `benchmarks/bench_suite.nim` main exits nonzero only if a hash mismatches. Nonzero allocation counts are printed but do not fail the audit.
5. The docstring of `stepVehiclesSubstep` and the tire widget header still claim zero heap allocations.

## 3. Measurements (Nim 2.4.4, release, `-d:nimAllocStats`)
Temporary probes are outside the repository in `/workspace/nim-physics-cycle328/`. The fix was applied only to an isolated copy.

Existing benchmark, ARC, warmup 10, frames 20, hashes validated:

| Scene | f32 allocs/step | f64 allocs/step | f32 hash | f64 hash | f32 / f64 median ms |
|---|---:|---:|---|---|---|
| vehicle_world (4 cars, 2 substeps) | 32.00 | 32.00 | 091580EFF91663D3 | E580C2EE320DB4A1 | 0.0306 / 0.0342 |
| vehicle_drivetrain (4 cars, 2 substeps) | 48.00 | 48.00 | EE3D784A602B9CB3 | 965248E0D108DC93 | 0.0416 / 0.0466 |

Custom probe: 60 Hz, 10 warmup steps, 20 measured steps per case, 28 cases. Timing was not used to compare the two builds.
- 0 vehicles: 0 allocations in every mode and both precisions.
- 2 substeps, legacy: 8 allocs/step for 1 car, 32 for 4 cars. Drivetrain: 12 and 48 respectively.
- Adding aerodynamic drag (CdA 0.8 m²) to either mode did not change the counts.
- 4 cars, f64: with 1 substep, 16 (legacy) / 24 (drivetrain); with 3 substeps, 48 / 72.
- f32 and f64 counts were identical for every paired case; every step of a given case had the same count.
- In these flat-ground cases with four wheels in contact: **allocations/step = S × (4 × V + D)**, where S is substeps, V vehicles and D driven wheels summed over drivetrain-enabled vehicles (2 per car here).
- Stack traces came from a separate build that instrumented the generated C at each increment of Nim's allocation counter. For one f64 car with 2 substeps: legacy, 8 allocations from the final wheel update; drivetrain, 4 from drivetrain prediction and 8 from the final wheel update.

Proposed fix: replace the nested closure with a private module-level `func frictionEllipseOverload[T: SomeFloat](fx, fy, dx, dy: T; clampEllipse: bool): T {.inline.}`, passing the captured values explicitly and keeping the exact expression
`if clampEllipse: max(T(1.0), hypot(fx / max(dx, T(1e-6)), fy / max(dy, T(1e-6)))) else: T(1.0)`.
The prototype used a thin local template to forward the two existing call sites; direct calls to the helper are equally acceptable and simpler.
- Fixed build: **0 allocations and 0 deallocations in all 28 cases**. All 28 final hashes equal the baseline hashes.

60 s hill-climb scene (`examples/drivetrain_hill_climb.nim`, 240 Hz, 14,400 steps, 1 substep), counting only allocations inside `step` / `stepParallel`; the first 240 steps are reported separately as warmup:

| Build | Precision | Workers | Warmup allocs | Measured allocs (14,160 steps) | Final hash | Scene passes |
|---|---|---:|---:|---:|---|---|
| baseline ARC | f64 | serial | 1,440 | 84,960 (every step, max 6) | 2DB0761F4D822114 | yes |
| baseline ARC | f32 | serial | 1,440 | 84,960 (every step, max 6) | A7F9ACEDD2F080CC | yes |
| fixed ARC | f64 | serial, 4, serial rerun | 0 | 0 | 2DB0761F4D822114 | yes |
| fixed ARC | f32 | serial, 4, serial rerun | 0 | 0 | A7F9ACEDD2F080CC | yes |
| fixed ORC | f64 | serial | 0 | 0 | 2DB0761F4D822114 | yes |
| fixed ORC | f32 | serial | 0 | 0 | A7F9ACEDD2F080CC | yes |

The hashes also match those recorded when Slice 82 landed (Note 330). Other terrains, wheel counts and solver policies still need the cycle 329 probes.

## 4. Sources and implications
1. **Nim manual, "Closures"** (https://nim-lang.org/docs/manual.html; local Nim 2.4.4 `doc/manual.md`): a nested procedure that accesses enclosing locals becomes a closure; captured variables live in a hidden environment, which may be allocated on the heap or on the stack if the compiler determines that is safe. The calling-conventions section likewise says an inner procedure that accesses its environment gets the `closure` convention. Implication: hoist hot helper functions and pass arguments explicitly; do not rely on compiler stack placement.
2. **Nim compiler, `compiler/lambdalifting.nim`** (https://nim-lang.org/docs/compiler/lambdalifting.html): its introductory comments put captured variables on the heap as the basic approach and describe placing non-escaping closures on the stack as a consideration. The observed generated code shows that this particular closure is heap allocated in Nim 2.4.4.
3. **Nim runtime**, local `lib/system/memalloc.nim`: `nimAllocStats` enables atomic increment of global allocation and deallocation counters; without it those increments disappear and `getAllocStats()` returns zero. The global counter therefore includes worker-thread allocations, and a measurement window should contain nothing but the step under test. Nim memory-management docs (`doc/mm.md`) describe ARC/ORC reference counting and thread separation.
4. **Choi, Gupta, Serrano, Sreedhar, Midkiff**, "Escape analysis for Java", OOPSLA 1999, doi:10.1145/320384.320386 (https://dl.acm.org/doi/10.1145/320384.320386). Escape analysis determines whether objects can be stack allocated. Compiler-dependent elision is an optimization, so a runtime allocation gate is more reliable than assuming elision.
5. **Wilson, Johnstone, Neely, Boles**, "Dynamic Storage Allocation: A Survey and Critical Review", IWMM 1995 (https://link.springer.com/chapter/10.1007/3-540-60368-9_19). General background on dynamic allocation and fragmentation; supports separating setup-time allocation from repeated simulation work.
6. **Jolt**, `Jolt/Core/TempAllocator.h` (https://github.com/jrouwe/JoltPhysics/blob/master/Jolt/Core/TempAllocator.h): temporary allocations are a LIFO stack; `TempAllocatorImpl` allocates one large block up front. **Jolt** `Jolt/Physics/Vehicle/WheeledVehicleController.cpp` still creates local `driven_differentials` and `driven_wheels` arrays and reserves them during the vehicle update. Jolt is therefore a reference for bulk allocation policy, not proof that every vehicle path is allocation-free.
7. **Rapier**, `src/control/ray_cast_vehicle_controller.rs` (https://github.com/dimforge/rapier/blob/master/src/control/ray_cast_vehicle_controller.rs; noted there as ported from Bullet's `btRaycastVehicle`): `DynamicRayCastVehicleController` stores `wheels`, `forward_ws` and `axle` persistently and resizes `forward_ws` and `axle` at the start of the update, reusing capacity. This matches our existing vehicle scratch buffers.
8. **MuJoCo**, "Simulation", internal stack section (https://mujoco.readthedocs.io/en/stable/programming/simulation.html): `mjData.arena` holds constraint data, whose size is unknown at the start of a step, and an internal stack for temporaries; top-level functions allocate stack space and release it.
9. **Bullet**, `src/LinearMath/btAlignedAllocator.h` (https://github.com/bulletphysics/bullet3/blob/master/src/LinearMath/btAlignedAllocator.h): allocations can be redirected to custom allocators; optional `BT_DEBUG_MEMORY_ALLOCATIONS` records file and line for regression detection of leaks. Compile-time allocation instrumentation is an established testing pattern.
10. **Mytkowicz et al.**, "Producing wrong data without doing anything obviously wrong!", ASPLOS 2009 (https://dl.acm.org/doi/10.1145/1508244.1508275). Timing measurements are sensitive to incidental setup. Use exact allocation counts as the hard gate and report timing separately from uninstrumented builds with repeated runs.

Alternatives considered:
- **Hoisted inline helper (selected for Slice 83):** small, preserves arithmetic, verified by prototype.
- **Direct duplication of the expression at both call sites:** also avoids a closure but duplicates logic.
- **Arena allocator:** useful for variable-sized temporaries, unnecessary for three scalar captures, and would add unsafe lifetime management.
- **Rely on compiler escape analysis:** not currently effective here and could change across compiler versions.

## 5. Cartograph
`.cartograph/library` and `.cartograph/departments` were already linked. Scanned all 67 library `widget.json` files and searched widget sources for allocation-counter code (`allocCount`, `nimAllocStats`, `getAllocStats`); only `universal-bench-stats-nim` matched that source search. `.cartograph/departments` contains only `woodworking`; no relevant vehicle or allocation widget was found there.

| Candidate | Fit |
|---|---|
| `universal-vehicle-tire3d-nim` 1.1.0 | **Primary fix.** Contains the closure. Engine imports it from `src/nim_physics/dynamics/vehicle.nim`; library and local sources are identical. Patch version 1.1.1 proposed, no public API change. |
| `universal-bench-stats-nim` 1.0.0 | **Reuse and extend.** Existing allocation measurement and timing statistics. Add a numeric, instrumentation-aware counter API. Used by tests and benchmarks; if imported into `src/`, it must be a thin wrapper like the other widgets. Tests can import the `cg/` widget directly. |
| `universal-drivetrain-nim` 1.0.2 | Test coverage for clutch and gear changes; not itself a traced allocation source. |
| `universal-aerodynamics3d-nim` 1.0.0 (library), local 1.1.0 | Scene coverage only. Leave the paused local check-in (OQ-S82-10) untouched. |
| `universal-fork-join-pool-nim` 1.3.0 | Reuse for parallel test runs. Pool creation and shutdown stay outside measurement. |
| `universal-fp-state-hash-nim` 1.0.0 | Reuse through existing `worldStateHash` plus vehicle hashing for determinism. |
| `universal-gen-arena-nim` 1.2.0 | Not selected for the fix; positional object storage does not remove a closure. |
| `universal-contact-manifold3d-nim` 1.1.0 | Not needed directly; its zero-allocation `*Into` API is an existing pattern for caller-owned output. |

No duplicate engine implementation and no new widget are needed. Do not edit `.cartograph/library` directly; use the normal local `--no-publish` check-in only during the build.

## 6. Draft Slice 83 specification (not frozen)

### 6.1 API
- **Tire widget 1.1.1:** private `frictionEllipseOverload` as in §3. Public signature, returned fields and floating-point operations of `stepRelaxationAndWheelSpin` stay unchanged. No public vehicle API change, no snapshot format change.
- **`universal-bench-stats-nim` (proposed 1.1.0):**
  - `const AllocStatsEnabled* = defined(nimAllocStats)` exposes whether counting is active.
  - `template countAllocs*(body: untyped): AllocDelta`: numeric capture without string formatting. Compare two implementations in cycle 329: Nim exposes `AllocStats` fields as private, so either compare equality against `AllocStats()` for a zero test or format once only when nonzero. The research probe read the fields through a layout mirror; **do not ship that layout-dependent cast**.
  - `AllocAudit*`: preallocated accumulator with `steps`, `allocs`, `deallocs`, `violatingSteps`, `firstViolatingStep`, `maxStepAllocs`.
  - `template auditStep*(audit: var AllocAudit; body: untyped)` and `func auditPassed*(a: AllocAudit): bool`.
  - A zero-count result is valid only if instrumentation is enabled. In an uninstrumented build the strict gate must fail with a message naming `-d:nimAllocStats`; it must never silently pass.
  - Keep existing `measureAllocDelta` behavior for compatibility.
- **Tests:** `tests/test_slice83_vehicle_allocs.nim` with `.nims` defining `nimAllocStats`, `opt=speed`, `threads=on`, both precisions. Add a second ORC run through the existing test-runner conventions or a separate `.nims` variant; decide in cycle 330 how to limit the extra compile cost.
- **Benchmark:** add `--require-zero-alloc` or equivalent; make `nimble bench_allocs` fail after printing all records if any selected allocation-audited vehicle scene (legacy, drivetrain, and a new aero variant) has nonzero allocations. Require all expected vehicle records to be present when the full audit runs, reject unknown scene names under strict mode, and leave exact integers for the decision rather than rounded averages. Timing-only `nimble bench` remains uninstrumented.
- If a non-vehicle benchmark also reports allocations, list it in the output but do not silently expand or weaken the vehicle requirement; decide the scope for other scenes after the cycle 329 audit.

### 6.2 Gates and end-to-end `step()` tests
- **S83-1 Tire kernel:** direct `stepRelaxationAndWheelSpin` for f32/f64, `clampEllipse` on and off, low/high speed, inside and outside the friction ellipse, zero load and zero dt. Zero allocations; outputs and mutated state/omega bit-identical to stored pre-change references.
- **S83-2 Legacy world:** 1 and 4 cars on static ground through `world.step()`, launching, steering and braking; 0 allocations on every measured step.
- **S83-3 Drivetrain:** manual and automatic drivetrains, including clutch slip, lock, upshift, downshift, reverse and low-speed braking, with and without aero drag; assert that the intended modes were actually reached.
- **S83-4 Surfaces:** heightfield, dynamic ground body, Bekker–Wong–Reece soil, mixed vehicles, airborne wheels and landing; 0 allocations after a declared warmup.
- **S83-5 Sleep and lifecycle:** parked cars sleep and wake; add a vehicle outside the measurement window, warm up again, then require zero; destroy a chassis and continue stepping. Structural changes may allocate during the explicit API call and its declared rewarmup only.
- **S83-6 Snapshot:** `saveWorldBytes` / `restoreWorldBytes` mid-run (outside measurement); continuation is bit-identical and returns to zero allocations after at most a declared 60-step warmup.
- **S83-7 Parallel determinism:** serial, 1, 4 and 8 workers and a serial rerun give bit-identical body and vehicle hashes, compared against pre-Slice-83 reference hashes, under ARC and ORC. Allocation counter is global, so worker allocations are included.
- **S83-8 Gate self-test:** an empty measured block records 0; a planted allocation of one sequence, even if immediately freed, fails; a single allocating step in a long zero-allocation run fails; missing instrumentation fails; an empty audit (zero steps) fails. Use a volatile/noinline allocation so optimization cannot remove the planted control. Exercise the benchmark's strict exit through a shared evaluator function.
- **S83-9 Integration:** default `nimble test` via `publish.sh run-locked`, register expected OK counts, update time-budget metadata, `nimble bench` hashes, `nimble bench_allocs`, `nimble verify_pkg` and clean install. Serialize tire widget validation with other builds because of OQ-S82-9, and do not override Cartograph contamination warnings.

### 6.3 Adversarial sweep
Seeded deterministic sweep, both precisions:
- vehicle counts 0, 1, 2, 4, 8; wheel counts 2, 3, 4, 6, 8 (drivetrain only where supported; otherwise legacy), including mixed wheel counts so shared scratch grows at its high-water mark;
- substeps 1, 2, 3, 4; dt = 1/30, 1/60, 1/120, 1/240 s;
- mass 150, 1,300, 20,000 kg; open and limited-slip differentials for legacy, open only for drivetrain;
- `clampEllipse` both values; friction and loads near zero and very high; speeds around the damping fade and brake-hold thresholds;
- abrupt control changes, reverse, handbrake, clutch disconnect, drivetrain attach/detach between warmed windows;
- NaN/Inf control values under the existing numerical policies: confirm existing error/rollback behavior is unchanged, then restore valid controls and verify subsequent steady steps.

Use a pairwise or seeded subset if the full Cartesian product would exceed the suite time budget, while retaining every single-factor value. Freeze the exact case list in cycle 330. Record warmup allocations separately; never reset the audit merely because a later phase allocates.

### 6.4 Proof-of-viability scene
New `examples/vehicle_alloc_convoy.nim`: **6 vehicles over 90 s at 120 Hz with 2 substeps = 10,800 `world.step()` calls and 21,600 substeps**. Four cars use automatic drivetrains and aero drag (passenger cars and a heavier vehicle); two use legacy drive. Precreate a course with a flat start, speed bumps, a soft-soil (sand) patch, a floating/moving platform, a crest that briefly unloads the wheels, an 8 % hill and a descent. Separate lanes avoid dependence on collisions between cars; one pair may share a dynamic platform to exercise ground reactions.

Timeline:
1. 0–1 s: settling; exclude only this fixed warmup from the steady-state gate, but still report its counts.
2. 1–20 s: launch, shift up, weave gently between lane boundaries.
3. 20–50 s: cross bumps, sand, moving platform and crest.
4. 50–70 s: climb and descend with engine braking.
5. 70–90 s: brake to a stop; enable normal sleeping before the run so parked legacy cars can sleep; at 82 s wake them with a small throttle input.
   
If the fixed geometry cannot fit this timeline, retain the phases and record adjustments before freezing.

Acceptance:
- finite state, upright vehicles (pitch and roll below 30°), each vehicle completes the course or reaches its designated stopping point;
- coverage counters prove that sand contact, moving-platform contact, wheel unloading, at least two upshifts, braking, sleep and wake all occurred;
- **0 allocations on every individual step after warmup**, including control updates if they are part of the engine API (control setting is measured separately from the physics step);
- run f32 and f64, serial `step()`, `stepParallel()` with 1, 4 and 8 workers, and a serial rerun; ORC at least serial and 4 workers;
- record body + vehicle hash every 600 steps and at the end; require bit-identical streams across all runs of the same precision and against a reference recorded on 791d5c5 before changing the code;
- retain the existing 60 s hill-climb example and its Note 330 hashes as a second regression scene.

Timing comparison is informational: uninstrumented release builds, alternating before/after runs, report median and p99.

## 7. Next wake (cycle 329)
Probe soil, dynamic ground, sleep/wake, snapshots, nonstandard wheel counts and parallel multi-island worlds on baseline and fixed copies; design the numeric allocation-counter API without private-layout casts; audit remaining benchmark scenes to decide benchmark gate scope; freeze exact sweep and scene geometry in cycle 330.
