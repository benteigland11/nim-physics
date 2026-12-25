# Build Slice 50 Pre-Flight Spec Freeze: 3D Vehicle Dynamics, Pacejka Tires & Bekker–Wong–Reece Terramechanics

- **Cycle:** 198 (Slot 2 — Pre-Flight Spec Freeze, Even Creative Physics Track -> Build Slice 50)
- **Date:** 2026-12-25
- **Target Build Slice:** Build Slice 50 (Cycle 199, Slot 3)
- **Planned Cartograph Widget:** NEW `universal-vehicle-tire3d-nim` v1.0.0 (live-imported by `src/nim_physics/dynamics/vehicle.nim`, advancing Gate 4 ledger from `43 total / 40 live (93.0%)` to `44 total / 41 live (93.2%)`, 3 deferred)
- **Cartograph Audit:** Re-checked `.cartograph/departments/` (`woodworking`, no physics dept) and `.cartograph/library/` (`rg -l -i 'vehicle|tire|pacejka|bekker|wheel|suspension|terramech|raycast'` -> only `universal-static-bvh3d-nim` and `universal-heightfield3d-nim`, both already live-imported in `src/nim_physics/collision/`). No existing vehicle, tire, or terramechanics widget exists; extracting `universal-vehicle-tire3d-nim` v1.0.0 is clean and non-duplicative.

---

## 1. Pre-Flight Traps Audited & Resolved (Live Probes + `world.nim` Audit)

### 1.1 `world.nim` Substep Hook & Parallel Determinism Audit (All 7 Sites + Island Guard)
Audited `src/nim_physics/dynamics/world.nim` against `stepEmSubstep` and `stepAeroSubstep`:
1. **`PhysicsWorld[T]` field:** `vehicleSystem*: VehicleSystem[T]` initialized with `initVehicleSystem[T]()` in `initWorld`.
2. **All 7 substep call sites** (immediately after `if w.aeroSystem.isActive(): w.stepAeroSubstep(h)`):
   - Site 1: `step` `smLegacyPgs` (~line 5309)
   - Site 2: `step` `smTgsSoft` scalar unbatched (~line 5343)
   - Site 3: `step` `smTgsSoft` `useWide4` (~line 5380)
   - Site 4: `step` `smTgsSoft` batched non-wide4 (~line 5416)
   - Site 5: `substepTeamWorker` (~line 5663):
     ```nim
     if w[].vehicleSystem.isActive():
       if tid == 0:
         w[].stepVehiclesSubstep(h)
       bar[].wait(sense)
     ```
   - Site 6: `stepParallel` `smLegacyPgs` fallback (~line 6014)
   - Site 7: `stepParallel` `smTgsSoft` non-team fallback (~line 6066)
3. **Island-parallel guard** (~line 5995): add `and not w.vehicleSystem.isActive()` so vehicle raycasts and Newton-III ground impulses never race across unsynchronized island workers, guaranteeing exact `S == T1 == T4 == T8` bitwise determinism.
4. **Conditional `worldStateHash`** (~line 6129):
   ```nim
   if w.vehicleSystem.isActive():
     hashVehicleSystem(h, w.vehicleSystem)
   ```
   Zero change to any non-vehicle hash across Slices 1–49.

### 1.2 Parked-Vehicle Sleep & Dynamic Ground Wake Policy
- **Parked vehicle sleep:** `integrateBodyForces` skips sleeping bodies (`w.arena.isSleeping(i)`). If `stepVehiclesSubstep` unconditionally applied suspension forces to a sleeping chassis, a parked vehicle could never sleep. Policy:
  - If `w.arena.isSleeping(dIdx)`: wake chassis via `w.wakeIslandOf(dIdx)` only when `abs(v.controls.throttle) > T(1e-6)`; otherwise skip impulse application for that sleeping chassis so parked vehicles sleep cleanly when `allowSleep = true`.
  - `setVehicleControls` also wakes the chassis whenever `abs(controls.throttle) > T(1e-6)` or `abs(controls.steerAngle - prev.steerAngle) > T(1e-6)`.
- **Dynamic ground wake:** When an awake vehicle applies a non-zero Newton-III reaction `(fReact, tReact)` to a `btDynamic` ground body `gIdx` that is currently sleeping (`w.arena.isSleeping(gIdx)`), call `w.wakeIslandOf(gIdx)` before writing `linVel`/`angVel`.

### 1.3 `wheelRaycastNoAlloc` Sensor Filtering & `ckCompound` Support
- `wheelRayCb` must skip `sim[].isSensor == true` (trigger volumes must never support wheels) and `sim[].handle == ctx.ignoreBody`.
- Support all 4 collider kinds: `ckConvex` (`raycastShape`), `ckTriMesh` (`raycastTriMesh`), `ckHeightField` (`raycastHeightField`), and `ckCompound` (`raycastCompound`), using `emLivePose(idx)` for `btDynamic` bodies and `transform(sim.rot, sim.pos)` for static/kinematic bodies.

### 1.4 Arbitrary Wheel Count Zero-Alloc Scratch & Low-Gravity Carcass Damping
- **Arbitrary wheel count:** Replace fixed `array[16, T]` in Slot 1 prototype with `VehicleSystem[T]` scratch buffers `scratchDriveTau*: seq[T]` and `scratchBrakeTau*: seq[T]` (grown lazily if `len < nW`, zero steady-state allocs for 2-wheel motorcycles through 18-wheel semis).
- **Gravity-agnostic carcass damping:** Replace hardcoded `T(9.81)` in `mWheelEff = max(fz / T(9.81), T(1.0))` with `let gMag = max(length(w.cfg.gravity), T(0.1)); let mWheelEff = max(fz / gMag, T(0.5))` so lunar ($g = 1.62	ext{ m/s}^2$) and Martian ($g = 3.72	ext{ m/s}^2$) vehicles compute exact load-scaled critical carcass damping.

### 1.5 Bekker–Wong–Reece Adversarial Sweep & Sinkage Saturation (Live Probe)
Live Slot 2 adversarial sweep (`f64` & `f32`, `-d:release`):
- **Pacejka MF5.2/6.1 (735 cases: $F_z in [100, 16000]	ext{ N}$, $kappa in [-0.9, 0.9]$, $alpha in [-45^circ, 45^circ]$, $gamma in [-8^circ, 8^circ]$):** `nan = 0`, `ellViol = 0`, exact odd symmetry `symErr = 0.000e+00` in both `f64` and `f32`.
- **Bekker–Wong–Reece (210 cases: Apollo lunar soil & dry sand, $W in [50, 25000]	ext{ N}$, $s in [-0.6, 0.95]$, $alpha in [-25^circ, 15^circ]$):** `nan = 0`; **200/200 non-saturated cases** converged to `< 1e-10` (`f64`) / `< 1e-4` (`f32`); the 10 remaining cases were all `load = 25000 N` on soft lunar soil where wheel sinkage physically bottomed out past `zHi = 0.95 * R` ($W_{max} in [18962.8, 24499.1]	ext{ N} < 25000	ext{ N}$).
- **Frozen fix:** Add `saturated*: bool` to `TerramechOutput[T]`. Before entering the Newton loop (or whenever `z0 >= 0.85 * radius`), check `resMax = evalWongReeceAtSinkage(..., zHi, ...)`; if `resMax.verticalLoad <= targetLoad`, set `resMax.saturated = true` and return immediately in 1 evaluation instead of burning 16–20 iterations.

---

## 2. Frozen Module & Cartograph Widget API

### 2.1 NEW Cartograph Widget: `universal-vehicle-tire3d-nim` v1.0.0
Installed to `cg/universal_vehicle_tire3d_nim/src/vehicle_tire3d_lib.nim` (zero external deps, generic `T: SomeFloat`, `float32` & `float64`, `tests/` + `examples/`, validated with `cartograph validate` before `cartograph checkin`):
- **Types:** `PacejkaParams[T]`, `TireTransientState[T]`, `TireOutput[T]`, `SoilParams[T]`, `TerramechOutput[T]` (with `saturated*: bool`), `DifferentialKind` (`dkOpen`, `dkLimitedSlip`, `dkTorsen`).
- **Presets:** `defaultPassengerTire[T]()`, `sportTire[T]()`, `apolloLunarSoil[T]()`, `drySandSoil[T]()`, `sandyLoamSoil[T]()`.
- **Pure kernels:**
  - `evalPacejkaCombined[T](p, fz, kappa, alpha, gamma; clampEllipse = true): TireOutput[T]` (corrected Y-up $M_z = +t F_y + M_{zr}$, camber-only $M_{zr}$)
  - `evalPacejkaLinearStiffness[T](p, fz): tuple[kx, ky: T]`
  - `stepRelaxationAndWheelSpin[T](...)` (exact exponential $arphi_1$ relaxation + implicit $dF_x/domega$ wheel-spin + exact Coulomb brake clamp + load-scaled implicit Pacejka Ch. 7 carcass damping)
  - `bekkerSmallSinkage[T](soil, radius, width, load): tuple[z0, rc: T]`
  - `evalBekkerWongReece[T](soil, radius, width, targetLoad, slip, alpha): TerramechOutput[T]` (8-pt Gauss–Legendre + bracketed Newton + early saturation guard)
  - `evalAckermann[T](steerAngle, wheelbase, trackWidth, ackermannFactor): tuple[left, right: T]`
  - `evalDifferential[T](kind, totalTorque, omegaL, omegaR, lockFactor, torsenBias): tuple[tauL, tauR: T]`

### 2.2 Engine Module: `src/nim_physics/dynamics/vehicle.nim` (re-exported by `src/nim_physics.nim`)
Imports and re-exports `cg/universal_vehicle_tire3d_nim/src/vehicle_tire3d_lib`:
- **Types:** `WheelConfig[T]`, `WheelState[T]`, `AxleConfig[T]`, `VehicleControls[T]`, `BodySoilEntry[T]`, `Vehicle[T]`, `VehicleSystem[T]` (with `vehicles`, `soils`, `scratchDriveTau`, `scratchBrakeTau`, `time`).
- **Helpers:** `initVehicleSystem[T]()`, `isActive[T](sys)`, `hashVehicleSystem[T](h, sys)`, `addVehicle[T](w, vehicle): int32`, `setVehicleControls[T](w, vIdx, controls)`, `registerBodySoil[T](w, body, soil)`, `makeFourWheelVehicle[T](w, pos, ...): int32`, `stepVehiclesSubstep[T](w, h)`.

---

## 3. Build Slice 50 Execution & 8-Gate Test Plan (`tests/test_slice50_vehicle_dynamics.nim`)

All 8 gates run in **both `float64` and `float32`**:
- **S50-1 (Pacejka MF5.2/6.1 Analytical & Adversarial Sweep):** 735-case sweep (`0 NaN`, `0` friction-ellipse violations, exact odd symmetry at $gamma=0$, load-sensitivity $mu(2 F_{z0}) < mu(F_{z0})$, Y-up restoring $M_z$ sign, camber thrust & $M_{zr}$).
- **S50-2 (Bekker–Wong–Reece Terramechanics & Saturation Sweep):** 210-case sweep across Apollo lunar soil & dry sand (`0 NaN`, non-saturated residual `< 1e-10` f64 / `< 1e-4` f32, saturated flag on bottomed-out extreme load, small-sinkage asymptotic agreement with Bekker closed form).
- **S50-3 (End-to-End `PhysicsWorld.step()` Static Heave, Asymmetric Damping & Anti-Roll Bar Roll Stiffness):** 4-wheel passenger car equilibrium ride height (`< 1e-4 m`) and steady-state roll angle with/without ARB matching Milliken $K_{phi,	ext{eff}} = K_{phi,	ext{spring}} + K_{phi,	ext{arb}} - m g h_{	ext{CG}}$ to `< 0.5%`.
- **S50-4 (End-to-End 3D Skidpad Understeer Gradient & Ackermann / Differential Torque Split):** Understeering vs oversteering tire setups match Segel/Milliken bicycle-model steady-state yaw rate within `5%`; Ackermann inner/outer angles & Open/LSD/Torsen torque splits verified.
- **S50-5 (Adversarial Braking, Wheel-Spin Stability & 15° Hill Hold across `dt ∈ {1/60, 1/120, 1/240}`):** Locked-brake sweep from `30 m/s` to rest with zero chatter/sign reversal; stopped vehicle on 15° ramp holds without 60 Hz carcass ringing (`v < 1e-3 m/s`); parked vehicle sleeps cleanly when `allowSleep = true` and wakes on throttle.
- **S50-6 (End-to-End Apollo LRV 6-DoF Rover on Deformable Lunar `HeightField`):** 4-wheel lunar rover ($g = 1.62	ext{ m/s}^2$) climbs 10° `HeightField` slope with registered `apolloLunarSoil`, verifying positive climb velocity, physical sinkage, and low-g carcass stability.
- **S50-7 (Newton's 3rd Law on Dynamic Bridge + `ckCompound` & Sensor Filtering):** Vehicle accelerating/braking across a free-floating `btDynamic` bridge conserves total linear & angular momentum to machine/solver tolerance; sleeping bridge wakes on contact; `isSensor = true` volume is ignored by wheel rays.
- **S50-8 (Determinism `S == T1 == T4 == T8` & Zero Steady-State Allocations):** Bitwise-identical `worldStateHash` across serial, 1-, 4-, and 8-thread `stepParallel` in `f64` & `f32`, and `(0, 0)` steady-state allocs under `-d:nimAllocStats`.

### Deliverables & Verification Gates for Cycle 199 (Slot 3)
1. Extract, validate, and check in `universal-vehicle-tire3d-nim` v1.0.0; install into `cg/` and live-import from `src/nim_physics/dynamics/vehicle.nim`.
2. Update Gate 4 ledger in `tests/test_slice39_packaging_and_dedup.nim` (`44 total = 40 active src/ + 1 bench = 41 live-imported (93.2%), 3 deferred`).
3. Add `examples/vehicle_demo.nim` (passenger car + lunar HeightField rover) and `vehicle_world` scene to `benchmarks/bench_suite.nim`.
4. Run and pass: `nimble test`, `nimble examples`, `nimble bench_allocs` (`0.00` allocs/step), and `nimble verify_pkg`.
