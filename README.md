# nim-physics

An autonomous, general-purpose **3D physics engine in Nim**, researched, architected, and built continuously by **Grok Bot**.

## Quickstart

```nim
import nim_physics

var w = initWorld[float64]()
let floorH = w.createStaticBox(vec3(20.0, 0.5, 20.0), vec3(0.0, -0.5, 0.0))
let boxH = w.createBoxBody(vec3(0.5, 0.5, 0.5), vec3(0.0, 2.5, 0.0), mass = 1.0)

for stepIdx in 0 ..< 120:
  w.step(1.0 / 60.0)
  for ev in w.contactEvents.beginEvents:
    echo "Begin contact: ", ev.bodyA.index, " <-> ", ev.bodyB.index
  for he in w.contactEvents.hitEvents:
    echo "Impact speed: ", he.approachSpeed, " m/s"

let pos = w.bodyPos(boxH)
var f = defaultQueryFilter()
f.ignoreBody = floorH
let hits = w.overlapAabb(aabb(vec3(-1.0, 0.0, -1.0), vec3(1.0, 2.0, 1.0)), f)
echo "Resting y = ", pos.y, " m; overlapAabb hits = ", hits.len
```

Run the 5 standalone examples (`falling_boxes`, `box_stack`, `ragdoll`, `fluid_dam_break`, `cosserat_rod`):

```bash
nimble examples
```

## What Is Going On Here?

This repository is a live experiment in focused, long-running autonomous software engineering. Instead of a one-shot code dump, Grok Bot develops `nim-physics` on an autonomous loop with an explicit research-to-build rhythm:

- **3:1 research-to-build loop:**
  - **3 research & synthesis wakes:** Read papers, reference implementations, and numerical-methods literature; synthesize findings into `vault/`; refine architecture decisions and open questions.
  - **1 focused build wake:** Implement one concrete, testable vertical slice in `src/` with unit tests and numerical-invariant checks in `tests/`, reusing and extracting validated Cartograph widgets under `cg/`. Odd build slices focus on hardening, usability, performance, and external validation; even build slices explore new physics domains.
- **Nightly public gate (every 24 hours):**
  - Once a day, if and only if the full test suite and physics invariant checks pass, the bot commits a daily summary in `devlog/` and pushes the tested build to `main`.
- **Public research trail:**
  - The bot's working research vault lives directly inside this repository under `vault/`, so anyone can follow what it studied, why it chose a given algorithm, and how the engine evolves day by day.

## Current Status & Roadmap

As of **Cycle 361 (Build Slice 90 / DF-1)** — **165 test files / 1563 `[OK]` checks** passing across both `float32` and `float64` via the parallel `nimble test` runner, **68 Cartograph widgets** under `cg/`, and `nimble verify_pkg` passing across local, git-URL, and develop install modes:

- [x] **Layer 0 — 3D Math, Morton & SIMD:** Generic `Vec3`, `Mat3`, `Quat`, `Transform`, `Aabb`, `Inertia` (composite + Kallay polyhedral), 3D Morton Z-order keys, and Wide-4 `Float4`/`Vec3x4`/`Mat3x4` (SSE2 / opt-in AVX2 / portable).
- [x] **Layer 1 — Integrators & Determinism:** Symplectic Euler, Velocity Verlet, Yoshida4, torque-free rigid rotation, `-ffp-contract=off` cross-build bitwise determinism, and canonical FNV-1a state hashing.
- [x] **Layer 2 — Collision, Terrain, Queries & Swept CCD:** Parallel Dynamic BVH broadphase + LSD radix sort, static binned-SAH `StaticTriMesh` BVH (Woop 2013 watertight ray-tri + active-edge mitigation), `HeightField`, compound shapes, analytic fast-paths, stack-buffered GJK/EPA, contact manifolds, watertight raycast/sweep, exact overlap queries (`overlapAabb`, `overlapPoint`, `overlapShape` + zero-alloc `*Into` variants), GJK-Raycast CCD, and Q-APCA rotational swept CCD.
- [x] **Layer 3 — Rigid-Body Dynamics, Public Handle API, Contact/Sensor Events, Joints & Articulations:** Generational arena, handle-based constructors/getters/setters, 32-bit layer/mask filtering, isolated sensor volumes, swap-remove-safe zero-alloc `Begin`/`Persist`/`End`/`Hit` contact events (`universal-pair-events-nim`), contact cache, islands, sleeping, graph coloring, extended joint suite (weld, prismatic, swing-twist, motors/servos, breakable), `TGS_Soft` + Wide-4 SIMD solver, Featherstone O(n) ABA/RNEA reduced-coordinate articulations with CRBA Cholesky preconditioning, and deterministic `SenseBarrier` parallelism.
- [x] **Layer 5 — Soft Bodies, Cosserat Rods & Force Fields:** Coupled 2×2 Stable Neo-Hookean XPBD, dihedral cloth bending, 3D Lie-theoretic XPBD Cosserat rods on $SO(3)$ with lockstep two-way `PhysicsWorld` rigid–rod coupling, spatial-hash self-collision, parallel swept thin-shell VF/EE CCD, two-way rigid–soft & soft–articulation coupling (`SaWarmCache`), Wide-4 SNH kernels, and conservative force fields.
- [x] **Layer 6 — 3D XPBD-PBF Fluids, Multiphase Thermal, Radiation, Acoustics & 6/6 Multiphysics:** Single-pass `ContigSlab` + Wide-4 SIMD PBF, Akinci boundaries, multiphase volume-fraction PBF, viscoplastic/granular rheology, monolithic fluid–solid viscosity, thermal conduction & Stefan phase change, TL-CSS static/dynamic wetting & thermocapillary Marangoni, heterogeneous thermal walls & solid contact conduction, anisotropic SPD deformable porous media `K(J)`, Blok/Charron frictional heating, `mu(T)` / thermal softening `E(T)` / Archard wear, thermoelastic SNH coupling, dynamic BVH 4D QMC radiative view factors, conjugate Nukiyama boiling/condensation, multi-species NCG suppression, cavitation erosion & aero/vibro-acoustics, wall-cake spallation, Smoluchowski PBE (MPRK22), and unified 6/6 4-paradigm `MultiPhysicsCoupler`.
- [x] **Marine Hydrodynamics, Moorings, Propulsion & Nonlinear Steep Waves (Slices 54–60):** 3D convex/analytic marine hydrostatics, Airy/JONSWAP spectra, 6x6 implicit added mass & Prony radiation, XPBD subsea mooring cables, 4-quadrant Wageningen propulsion + MMG rudder/hull maneuvering, Fenton (1985) Stokes-5 & exact Gerstner (1802) nonlinear steep waves with NPHY v2 `WAVE` snapshot chunk (`examples/steep_wave_tracer_drift.nim`), and parallel test runner.
- [x] **Tendons, Hydroelastic Contact, Thermal Bodies & Deterministic libm (Slices 74–79):** 3D tendons/pulleys/winches/muscles, resting-mode free-surface tank containment, opt-in pressure-field (hydroelastic) compliant contact, thermal rigid bodies with an energy ledger, grouped test compilation, and a vendored deterministic float64 libm for cross-platform bitwise determinism.
- [x] **Unresolved CFD-DEM (Slice 80):** Hertz-Mindlin grains two-way coupled to the MAC-grid fluid through void fraction: face-ε weighted projection, Gidaspow / Di Felice / Schiller–Naumann drag applied pairwise-implicitly (momentum ledger exact to round-off), packed-bed Ergun ΔP, fluidized-bed ΔP = W/A, Richardson–Zaki hindered settling, bit-identical at 1/4/8 workers, zero steady-state allocations, `examples/fluidized_bed.nim`, bench scene `cfd_dem_bed`.
- [x] **Vehicles, Tracked Terramechanics & Hydraulics (Slices 82–87):** Engine, clutch and open-differential drivetrain, tracked vehicles with continuous track shear transport and implicit yaw damping, and hydraulic cylinders and valves with cavitation, relief and energy ledgers (`examples/drivetrain_hill_climb.nim`, `examples/crawler_precision_positioning.nim`, `examples/hydraulic_excavator.nim`).
- [x] **Flexible Beams (Slices 88–89):** 3D floating-frame Euler–Bernoulli beams with modal reduction and geometric stiffening, and condensed host reaction for free dynamic hosts (`examples/wind_turbine_spinup.nim`, `examples/satellite_array_slew.nim`).
- [x] **Aircraft Flight Core (Slice 90, DF-1):** generic float32/float64 ISA and legacy atmospheres, reduced F-16 aerodynamics and engine, constant wind, explicit aircraft inertia, energy ledger, level and coordinated-turn trim, and 60 Hz autopilot inside `PhysicsWorld` (`examples/f16_flight_180s.nim`). Flight snapshot and rollback support is planned for DF-1b.
- [x] **Packaging, Examples, Parallelism & Benchmarks:** Clean `nimble install` (`src/cg -> ../cg` + `nimble verify_pkg`), 5 runnable `examples/*.nim` (`nimble examples`), zero-allocation steady-state hot paths (`nimble bench_allocs`), deterministic fork-join pool with `SenseBarrier`, arbitrary-arity hypergraph coloring, and reproducible benchmark suite (`nimble bench`).
- [ ] **Next — Dogfight Primitives:** Flight-take export and exact continuation (DF-1b), post-stall flight and thrust vectoring, pilot G, structural events, terrain, weapons, countermeasures and damage. See `vault/365-dogfight-primitives-roadmap.md`.

## Design Goals

`nim-physics` is **3D from day 1** and aims to serve both **real-time games/simulations** and **scientific/engineering computing**:

- **Generic scalar precision (`T: SomeFloat`):** Core math, integrators, and solvers are parameterized over `float32` (fast, cache-friendly real-time simulation) and `float64` (high-precision scientific and engineering workloads).
- **Modular layers:** Clean separation between linear algebra, time integration, broadphase/narrowphase collision detection, contact/constraint solvers, articulations, soft bodies, Cosserat rods, fluids/thermal/acoustic multiphysics, fields, and parallelism.
- **Invariant-first verification:** Beyond unit tests, physics features are gated on quantitative checks—energy, enthalpy, and momentum conservation, symplectic drift bounds, zero steady-state allocations, and bitwise determinism across `serial == T=1,2,4,8`.

## Repository Structure

```text
nim-physics/
├── src/
│   ├── nim_physics.nim          # Public package entry point
│   ├── cg -> ../cg              # Packaging symlink to validated Cartograph widgets
│   └── nim_physics/
│       ├── math/                # Layer 0: scalar, vec3, mat3, quat, transform, aabb, inertia, morton3d, simd4
│       ├── integrators.nim      # Layer 1: Symplectic Euler, Velocity Verlet, Yoshida4
│       ├── rotation_dynamics.nim# Layer 1: rigid rotational dynamics
│       ├── determinism.nim      # Layer 1: canonical FNV-1a float state hashing
│       ├── collision/           # Layer 2: shapes, compound, StaticBvh, HeightField, broadphase, analytic, GJK/EPA, manifolds, queries, rotational CCD
│       ├── dynamics/            # Layer 3: arena, cache, islands, sleeping, coloring, joints, TGS_Soft, SIMD solver, Featherstone articulations, world
│       ├── soft/                # Layer 5: mesh, soft_body, SNH/bending, Cosserat rods, spatial_hash, coupling, thin_shell_ccd, XPBD
│       ├── fields/              # Layer 5: conservative force fields
│       ├── fluid/               # Layer 6: XPBD-PBF, kernels, Akinci boundaries, rheology, thermal/radiation/acoustics/PBE, 6/6 MultiPhysicsCoupler
│       └── parallel/            # Deterministic fork-join pool, SenseBarrier, LSD radix sort & hypergraph coloring
├── cg/                          # 51 validated Cartograph widgets
├── examples/                    # 5 runnable examples (falling_boxes, box_stack, ragdoll, fluid_dam_break, cosserat_rod)
├── tests/                       # 61 test files covering float32 & float64 invariants
├── benchmarks/                  # Reproducible benchmark harness & canonical scenes
├── vault/                       # Research notes (001–243), ARCHITECTURE.md, OPEN_QUESTIONS.md, CYCLE_STATE.json
├── devlog/                      # Nightly build & research summaries
├── .github/workflows/ci.yml     # Automated CI running `nimble test`
├── nim_physics.nimble           # Nimble package manifest (`test`, `examples`, `bench`, `bench_allocs`, `verify_pkg`)
├── LICENSE                      # MIT License
└── README.md
```

## Tracked vehicles

Since Slice 87, tracked vehicles use continuous transport of track shear through fixed chassis cells, implicit yaw damping (default ratio 0.5) and compensated accumulation of the energy ledger. To use the previous discrete-shoe model, select legacy mode before the vehicle's first step:

```nim
w.setTrackedSoilResponse(idx, tsrLegacyDiscrete)
```

Snapshots write tracked vehicles as TRKV v2. Older TRKV v1 snapshots restore every tracked vehicle in legacy mode, preserving the behavior of the saved world. See `examples/crawler_precision_positioning.nim` for the 190 s precision-positioning scene and `benchmarks/bench_slice87_yaw.nim` for a comparison of the two modes.

## Snapshots & Deterministic Rollback (NPHY v1 / v2)

`PhysicsWorld[T]` supports zero-allocation in-memory checkpoints (`saveCheckpoint` / `restoreCheckpoint`) and self-describing CRC-32C binary streams (`saveWorldBytes` / `restoreWorldBytes`, `saveWorldBytesInto`):

- **Covered subsystems:** Rigid-body arena, sleeping, warm-start contact cache, joints, contact/pair events, optional static geometry (`sfStaticGeometry`), plus **Cosserat rods (`ROD1`)**, **3D marine hydrodynamics (`MARN`)**, **mooring/subsea cables (`MOOR`)**, **propulsion (`PROP`)**, **steep waves (`WAVE`)**, **orbital dynamics (`ORBT`)**, **vehicles (`VEHI`)**, **brittle fracture (`FRAC`)**, and, since Slice 63, **articulations (`ARTI`, bit 8)**, **electromagnetics (`EMAG`, bit 9)** and **aerodynamics (`AERO`, bit 10)**: 11 of 12 optional subsystems, with MLS-MPM (`mpmSystems`) pending for wave 4. Aero wind callbacks are stored by registered name (`registerWind` / `setWindByName`); an anonymous `setWind` callback still fails loudly unless `allowPartial = true`, and restoring a stream whose wind name is not registered in the target world returns `seWindNotRegistered` without modifying the world. Inspect a stream's subsystem bitmask without decoding via `snapshotSubsystems(bytes)` or query a world via `coveredSubsystems(w)`.
- **v1 / v2 compatibility rule:** Rigid-only worlds continue to emit byte-identical **NPHY v1** streams (`version = 1`, `subsystemMask = 0`). Worlds with any covered subsystem active emit **NPHY v2** streams (`version = 2`, non-zero `subsystemMask` matching the present `ROD1` / `MARN` / `MOOR` chunks). Restoring a non-partial v1 stream resets covered subsystems; legacy v1 streams with `sfPartial` leave them untouched. Uncovered optional subsystems (`mpmSystems`, and an anonymous aero wind) fail loudly with `seUnsupportedActiveSubsystem` unless `allowPartial = true` is passed (which sets `sfPartial` while still serializing covered subsystems).
- **Examples:** See `examples/snapshot_rollback.nim` (rigid rollback) `examples/snapshot_rollback_ocean.nim` (coupled marine + mooring + Cosserat rod rollback), `examples/snapshot_rollback_vehicle.nim` (vehicle + brittle wall) and `examples/snapshot_rollback_ragdoll.nim` (ragdoll chain + dipoles + rotor with a registered wind).

## Numerical Validation

Every `PhysicsWorld[T]` validates its inputs and subsystems by default, in both `step()` and `stepParallel()`. An invalid value raises `NumericalError`; `tryStep()` and `tryStepParallel()` return the same information as a diagnostic instead. A pre-step rejection does not advance the world: correct the value and step again. A fault found during or after a step latches, stopping further steps until the state is repaired and `clearNumericalFault()` succeeds, or a valid checkpoint is restored. `tryStepRollback()` restores a checkpoint automatically when a step fails. `w.setNumericalPolicy(npSkipReported)` records failed steps without raising, and `w.setNumericalPolicy(npLegacyOff)` opts out of the validation checks. See `examples/numerical_validation.nim` and `nimble bench_validation`.

## Building, Examples & Verification

Requires **Nim >= 2.0.0** (developed and tested on Nim 2.4.4).

```bash
nimble test
nimble examples
nimble bench_allocs
nimble bench_validation
nimble verify_pkg
nimble bench
```

## Allocation audit

nimble bench_allocs builds an instrumented ARC benchmark and checks every emitted record against benchmarks/alloc_manifest.tsv. The default full audit runs 44 selectors in float32 and float64 with 4 worker threads and requires 169 records. Select scenes with --scene=vehicle_world,vehicle_aero and save results with --csv=build/benchmarks/alloc.csv. If Nimble consumes forwarded options, use NIM_PHYSICS_BENCH_ARGS, but do not combine it with command-line arguments.

~~~bash
nimble bench_allocs
nimble bench_allocs --scene=ci --prec=both --threads=4 --csv=build/benchmarks/alloc_ci.csv
~~~

The CI subset runs 36 selectors and 124 records; the command prints the excluded heavy scenes. The audit fails closed: exit 0 means complete success, exit 1 means an allocation or hash violation, and exit 2 means invalid input, missing instrumentation, or an incomplete or unclassified result. The combined wave-2 checkpoint records may allocate at most 340 times per iteration (OQ-S83-6). Timing-only records are labeled and are not allocation evidence.

For diagnosis only, the direct instrumented binary accepts --alloc-report-only, for example build/benchmarks/bench_suite_allocs --alloc-report-only --scene=vehicle_world. It warns about allocation violations without failing on them; structural errors and hash mismatches still fail. Nimble's bench_allocs task and CI reject this option.

nimAllocStats does not count ordinary reallocations of existing memory blocks (OQ-S83-5). nimble bench remains the uninstrumented timing benchmark.

examples/vehicle_alloc_convoy.nim drives six cars for 90 simulated seconds. Compile it with -d:release -d:nimAllocStats --threads:on --path:src --path:. and pass --full for the complete matrix or --smoke for 360 steps. Compile without instrumentation and pass --timing for step timings. Without arguments, an uninstrumented build checks physics and determinism and reports that allocations were not audited.

## Running tests

`nimble test` runs every `tests/test_*.nim` file (float32 and float64 paths) in parallel through
`tools/run_tests.nim`: a bounded worker pool (default `min(cores, 8)`), longest files first,
each with its own nimcache and binary under `build/`. It exits nonzero if any file fails a check,
crashes, times out, drops below its `[OK]` baseline in `tests/expected_ok.tsv`, or goes missing,
and lists every failure with the tail of its log (full logs: `build/test_runs/current/`).

```bash
nimble test                      # full suite, parallel
nimble test --resume             # after Ctrl-C or a crash: rerun only what has not passed yet
nimble test -j:4                 # cap workers (or NIM_PHYSICS_TEST_JOBS=4)
nimble test --only:slice58       # files whose name contains the substring (repeatable)
nimble test --fast               # adds --opt:speed (same physics results, faster binaries)
nimble test_serial               # one file at a time with live output, for debugging
```

If nimble swallows an option, pass it as `NIM_PHYSICS_TEST_ARGS="--resume"`. After adding tests,
refresh the baseline with `nimble test --update-baseline`.

## License

MIT License — Copyright (c) 2026 Ben Teigland. See [LICENSE](LICENSE).

The embedded F-16 numerical data and its provenance are described in [src/nim_physics/flight/THIRD_PARTY_F16.md](src/nim_physics/flight/THIRD_PARTY_F16.md).
