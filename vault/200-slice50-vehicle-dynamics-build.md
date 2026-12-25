# Cycle 199 (Slot 3 — Build Slice 50): 3D Vehicle Dynamics, Combined-Slip Pacejka Tires & Bekker–Wong–Reece Terramechanics

- **Cycle:** 199 (Slot 3 of 4 — Build Wake)
- **Date:** 2026-12-25 (America/Chicago, UTC-6)
- **Track:** Even Creative Physics Exploration — Build Slice 50
- **Predecessors:** Note 197 (Slot 0), Note 198 (Slot 1), Note 199 (Slot 2 Pre-Flight Spec Freeze)
- **Status:** SHIPPED & VERIFIED (committed locally on `main`; not pushed).

---

## 1. What Was Built

Implemented the frozen Slice 50 specification (Note 199) across Cartograph, `src/`, `tests/`, `examples/`, and `benchmarks/`, supporting generic `T: SomeFloat` (`float32` and `float64`) and 3D from day 1:

1. **Cartograph Widget — `universal-vehicle-tire3d-nim` v1.0.0 (`cg/universal_vehicle_tire3d_nim/`, 477 LOC src + 74 LOC tests):**
   - Pure-Nim, zero-dependency generic library (`src/vehicle_tire3d_lib.nim`, `tests/test_vehicle_tire3d.nim`, `examples/example_usage.nim`).
   - Implements:
     - Combined-slip Pacejka MF5.2/6.1 tire model (`evalPacejkaCombined`, `evalPacejkaLinearStiffness`) with corrected Y-up restoring self-aligning torque ($M_z = +t F_y + M_{zr}$), camber-only residual torque $M_{zr}$, load sensitivity, and optional friction-ellipse clamping.
     - Exact exponential $\varphi_1$ relaxation-length filter + coupled implicit $dF_x/d\omega$ wheel-spin integrator + exact Coulomb brake clamp + load-scaled gravity-agnostic Pacejka Ch. 7 carcass damping (`stepRelaxationAndWheelSpin`).
     - Bekker–Wong–Reece terramechanics (`bekkerSmallSinkage`, `evalBekkerWongReece`) with 8-point Gauss–Legendre stress integration, bracketed Newton sinkage solver, and early saturation guard (`TerramechOutput.saturated`) for extreme loads exceeding $z_{\max} = 0.95 R$.
     - Ackermann steering geometry (`evalAckermann`) and Open / Limited-Slip / Torsen differential torque splits (`evalDifferential`).
     - Presets: `defaultPassengerTire`, `sportTire`, `apolloLunarSoil`, `drySandSoil`, `sandyLoamSoil`.
   - Validated with `cartograph validate cg/universal_vehicle_tire3d_nim` (`Widget is valid`), widget `nimble test` (`float64` & `float32` kernels PASS), and checked in to `.cartograph/library/universal/universal-vehicle-tire3d-nim`.

2. **Thin Engine Adapter — `src/nim_physics/dynamics/vehicle.nim` (129 LOC, re-exported by `src/nim_physics.nim`):**
   - Live-imports `cg/universal_vehicle_tire3d_nim/src/vehicle_tire3d_lib` with zero shadow duplication.
   - Defines `WheelConfig[T]`, `WheelState[T]`, `AxleConfig[T]`, `VehicleControls[T]`, `BodySoilEntry[T]`, `Vehicle[T]`, `VehicleSystem[T]` (including reusable scratch buffers `scratchDriveTau`, `scratchBrakeTau`, `scratchWheelForce` for arbitrary wheel counts), `initVehicleSystem`, `isActive`, and `hashVehicleSystem`.

3. **`PhysicsWorld[T]` Substep Coupling — `src/nim_physics/dynamics/world.nim` (+495 LOC):**
   - Added `vehicleSystem*: VehicleSystem[T]` to `PhysicsWorld[T]`, initialized in `initWorld`.
   - Implemented zero-allocation `wheelRaycastNoAlloc` supporting `ckConvex`, `ckTriMesh`, `ckHeightField`, and `ckCompound`, skipping `isSensor == true` bodies and self-chassis, and using `emLivePose` for dynamic ground bodies.
   - Implemented `addVehicle`, `setVehicleControls`, `registerBodySoil`, `makeFourWheelVehicle`, and 3-pass `stepVehiclesSubstep(h)` (suspension raycasts -> asymmetric bump/rebound damping + ARB + Ackermann + differential torque split -> Pacejka or per-body Bekker–Wong–Reece soil + coupled implicit wheel-spin + Newton-III reaction impulses on dynamic ground bodies + parked-vehicle sleep & dynamic-ground wake semantics).
   - Wired `stepVehiclesSubstep(h)` into all 7 substep call sites (including `substepTeamWorker` with `tid == 0` + sense barrier), added `and not w.vehicleSystem.isActive()` to the island-parallel guard for exact `S == T1 == T4 == T8` determinism, and added conditional `hashVehicleSystem` to `worldStateHash` (zero impact on non-vehicle hashes).

4. **Tests, Example & Benchmark:**
   - `tests/test_slice50_vehicle_dynamics.nim` (561 LOC): All 8 frozen gates (`S50-1..S50-8`) in both `float64` and `float32`, including end-to-end `PhysicsWorld.step()` tests and adversarial sweeps.
   - `tests/test_slice39_packaging_and_dedup.nim`: Updated Gate 4 Cartograph ledger to `44 total = 40 active src/ + 1 bench = 41 live-imported (93.2%), 3 deferred`.
   - `examples/vehicle_demo.nim` (99 LOC): Runnable 3D passenger car (acceleration, cornering, braking to rest) + Apollo LRV climbing a 10° deformable lunar `HeightField`.
   - `benchmarks/bench_suite.nim` (+64 LOC): Added `vehicle_world` scene with deterministic state hash validation and steady-state allocation audit.

---

## 2. Verification & Measured Results

All verification gates were run live and passed with zero failures:

| Gate | Command / Scope | Measured Result |
|---|---|---|
| **Cartograph Validate** | `cartograph validate cg/universal_vehicle_tire3d_nim` + widget `nimble test` | `Widget is valid`; `float64` & `float32` widget kernels PASS; checked in to `.cartograph/library/universal/universal-vehicle-tire3d-nim` |
| **Slice 50 8-Gate Suite** | `nim c -r -d:release -d:nimAllocStats tests/test_slice50_vehicle_dynamics.nim` | `S50-1..S50-8` ALL PASS in both `float64` and `float32` (including `(0, 0)` steady-state allocs & `S == T1 == T4 == T8` determinism) |
| **Packaging & Dedup Gate** | `nim c -r -d:release tests/test_slice39_packaging_and_dedup.nim` | ALL 4 gates PASS; Gate 4 ledger `44 total = 40 active src/ + 1 bench = 41 live-imported (93.2%), 3 deferred` |
| **Full Test Suite** | `nimble test` | **51/51 test suites PASS (`752 [OK]`, `0 [FAILED]`)** |
| **Runnable Examples** | `nimble examples` | ALL examples PASS, including `examples/vehicle_demo.nim`: `[Passenger Car] vAccel=4.83 m/s \| cornerYawRate=0.272 rad/s \| vFinal=0.0004 m/s \| pos=(15.39, 0.89, -2.83)`; `[Apollo LRV 10-deg] pos=(0.63, 1.06) m \| vx=0.60 m/s \| avgSinkage=20.68 mm` |
| **Benchmark & Alloc Audit** | `nimble bench_allocs` | ALL scenes `0.00` allocs/step; `vehicle_world (T=1)` (`f64`): `0.0303 ms/step` (`sd 0.0005`, `p95 0.0324`, `max 0.0343`, `33037.1 steps/s`, `0.00` allocs/step, hash `708315479A91B176`) |
| **Clean Packaging Gate** | `nimble verify_pkg` | ALL 3 modes PASS (`local`, `git-url`, `develop`) with clean external consumer `import nim_physics` + `step()` |

---

## 3. Cartograph Reuse & Extraction Ledger

- **Searched:** `.cartograph/departments/` (no physics department) and `.cartograph/library/` for vehicle/tire/pacejka/bekker/terramechanics/suspension widgets (none existed; existing `universal-static-bvh3d-nim` and `universal-heightfield3d-nim` are already live-imported in `src/nim_physics/collision/`).
- **Extracted & Live-Imported:** `universal-vehicle-tire3d-nim` v1.0.0 -> `cg/universal_vehicle_tire3d_nim/`, live-imported directly by `src/nim_physics/dynamics/vehicle.nim` (zero shadow duplication).
- **Coverage Advance:** Gate 4 ledger advanced from `43 total / 40 live (93.0%)` to **`44 total / 41 live (93.2%)`**, leaving only the 3 deferred fluid shadow widgets (`pbf_fluid3d`, `fluid_coupling3d`, `rheology3d`) queued for Odd Hardening Wave 4 (Build Slice 51).

---

## 4. Newly Discovered Open Questions / Next Track

- **Next Up — Odd Hardening Track (Build Slice 51, Cycles 200–203):** Complete Cartograph Shadow-Widget Deduplication **Wave 4** on the final 3 deferred fluid shadow widgets (`universal-pbf-fluid3d-nim`, `universal-fluid-coupling3d-nim`, `universal-rheology3d-nim`) to reach **100% live Cartograph coverage (44/44)**, or audit any remaining hardening/usability items in `vault/OPEN_QUESTIONS.md`.
- **Future Vehicle Extensions (Creative Track candidates):** Multi-ray / swept-cylinder wheel contact for sharp curbs & stair climbing, engine torque-curve / automatic gearbox + clutch model, and articulated multi-body vehicle–trailer hitching.
