# 329 — Build Slice 82 SPEC FROZEN (Cycle 326, Slot 2, Even Creative Track): vehicle drivetrain

Date: 2026-12-31 (12:18 EST). Publisher at wake start: stage `pushed`, nothing pending, no run live. Builds on Notes 327 (research) and 328 (probes).

## Scope
Opt-in drivetrain per vehicle: engine speed DOF with torque curve, friction, rev limiter and idle governor; Karnopp stick–slip clutch solved over the lossless gear/differential Jacobian; manual or automatic transmission; per-step energy ledger; snapshot section DRVT. Open differential only in the Jacobian (existing `diffKind` LSD/Torsen keep working on the legacy path; drivetrain + LSD/Torsen = OQ-S82-4, out of scope — `setVehicleDrivetrain` rejects axles whose diffKind is not dkOpen with `dtUnsupportedDiff`).

## Hard compatibility rule
`drivetrain.enabled = false` (default) must leave every existing code path, hash, snapshot byte stream and stored reference bit-identical. All new per-wheel work happens only for vehicles with an enabled drivetrain. VEHI chunk is unchanged; drivetrain data goes in a new DRVT chunk.

## Cartograph
- Searched this wake again: `.cartograph/library/universal` (61 widgets) for drivetrain|clutch|gearbox|transmission|engine torque|stick-slip → none (only unrelated vibro-panel "transmission"). `.cartograph/departments` = woodworking only.
- **New widget `universal-drivetrain-nim`** (`cartograph create`, implement, test, example, `cartograph validate`, `cartograph checkin` only if validation passes; install into `src/cg/universal_drivetrain_nim`, import from `src/`, no shadow copy). Pure, zero-dependency, generic `T: SomeFloat`, no engine types:
  - `EngineParams[T]`: `inertia`, `maxTorque`, `idleRpm`, `maxRpm` (rev limiter: torque cut linearly to 0 over [maxRpm, maxRpm + limiterBand]), `limiterBand`, `frictionB0`, `frictionB1` (engine friction T_f = sign(ω)(b0 + b1|ω|), smooth near 0 with ω/ε like the widget's rolling resistance), `curveCount` + `curveRpm, curveFrac: array[16, T]` (fixed size, no seq — zero allocation), `idleGain`.
  - `evalEngineTorque(p, omega, throttle): T` — governor: effective throttle = max(throttle, clamp(idleGain·(idleRpm − rpm)/idleRpm, 0, 1)); torque = effThrottle·maxTorque·curve(rpm)·limiter(rpm); 0 when ω ≤ 0.
  - `evalEngineFriction(p, omega): T`.
  - `solveKarnopp(vStar, K, capacity): tuple[tau: T, stuck: bool]` — exactly the probe's function.
  - `TransmissionParams[T]`: `gearCount`, `gearRatios: array[8, T]`, `reverseRatio`, `clutchCapacity` (N m at the clutch), `mode` (tmManual / tmAuto), `shiftUpRpm`, `shiftDownRpm`, `switchTime`, `clutchReleaseTime`, `switchLatency`, `launchRpm` (auto launch engagement full at this RPM), `slipLimit` (no upshift above, default 0.1).
  - `DrivetrainState[T]`: `omegaE`, `gear` (int32, −1 R, 0 N, 1..n), `clutchU`, `switchLeft`, `releaseLeft`, `latencyLeft`, `pendingGear`, ledger accumulators `engineWork`, `frictionWork`, `clutchHeat`, `driveWork`, `ledgerResidualMax`.
  - `updateAutoTransmission(state, params, h, rpm, rpmRising, wheelsSlipping, throttle, forwardSpeed)` — Jolt-like state machine (Note 327) plus: reverse selected when throttle < 0 and |forwardSpeed| < 0.5 m/s; launch u = clamp((rpm − idleRpm)/(launchRpm − idleRpm), 0, 1) while in gear 1/R at low wheel speed and not shifting.
  - `clutchHeatStep(h, tau, omegaEbar, driveSpeedBar): T` = h·τ·(ω̄_e − ω̄_d).
  - Widget tests: Karnopp branch cases, engagement analytic (P1 numbers), curve interpolation, governor/limiter, shift state machine sequences. Example: two-inertia engagement printing heat vs analytic.
- **Tire widget** `universal-vehicle-tire3d-nim`: minor bump (e.g. → next minor). Add field `spinCompliance*: T` to `TireOutput` = h/denomW (pre-brake-clamp). No result changes: gate S82-9 (all existing references identical). If its checkin is blocked by a contamination or validation issue, record it and do NOT override; fall back to computing compliance by a second call (probe method) inside `src/` and record honestly.
- Reuse: `universal-fp-state-hash-nim` (hash), `universal-binary-codec-nim` (DRVT).

## Engine-side layout
- `src/nim_physics/dynamics/drivetrain.nim`: re-exports the widget; `Drivetrain[T]` = `enabled`, `engine`, `transmission`, `axleFinalDrive: array[4, T]`, `axleTorqueSplit: array[4, T]` (by axle index; split fractions sum to 1 over driven axles), `inputs` (`gearRequest: int32`, `clutchPedal: T` for manual), `state`, plus scratch per wheel (`array[16, T]`: J, ω*, c, held flag — max 16 wheels; `setVehicleDrivetrain` rejects more with `dtTooManyWheels`). `defaultHatchbackDrivetrain[T]()`: 1.6 L-class curve peaking ~150 N m at 4000 rpm, maxRpm 6500, I_e 0.2, b0 10 N m, b1 0.02 N m s, 5 gears {3.6, 2.1, 1.4, 1.0, 0.8}, R −3.5, final drive 4.0, capacity 300 N m, shift up 5500 / down 2500, switch 0.25 s, release 0.25 s, latency 0.5 s, launch 2200 rpm. (These are a game-plausible preset, not a measured car; document as such.)
- `Vehicle[T]` gains `drivetrain*: Drivetrain[T]` (zero-initialised = disabled).
- World API (`dynamics/world_drivetrain.nim`, included by world.nim like world_thermal): `setVehicleDrivetrain(w, vIdx, dt): DrivetrainError` (validates: driven axles have dkOpen, ratios finite and >0, reverse <0, splits sum 1, ≤16 wheels; initialises ω_e = idle), `setDrivetrainInputs(w, vIdx, gearRequest, clutchPedal)`, `vehicleDrivetrainState(w, vIdx): DrivetrainReport` (rpm, gear, clutchU, stuck, engineTorque, clutchTorque, clutchHeat total, engineWork, ledger residual max).
- Throttle semantics when enabled: `controls.throttle` ∈ [−1, 1]: magnitude is the gas pedal; negative selects reverse in auto at standstill. `maxDriveTorque` ignored. Brakes and handbrake unchanged.

## Per-substep algorithm (inside `stepVehiclesSubstep`, only for vehicles with enabled drivetrain)
1. Existing passes 1–2 (suspension, steering, brake torque split) unchanged. Skip the per-axle legacy drive split for these vehicles (scratchDriveTau = 0).
2. **Pass 3a (new, driven wheels only):** for each driven wheel compute the same kinematics as pass 3 (fz, vx, vz, ground, soil) via a shared helper factored out of the existing loop (the factoring must be bit-preserving for disabled vehicles — S82-9). Pre-update with drive 0 and **brake 0** on a copy of the tire state: ω_pre and c_i = spinCompliance (Pacejka) or h/denomW (BWR path) or h/I_w (wheel in air). Brake handling (OQ-S82-2, decided): dB = (h/I_w)·brakeTau; if |ω_pre| ≤ dB the wheel is **held**: ω*_i = 0, c_i := 0; else ω*_i = ω_pre − sign(ω_pre)·dB.
3. **Pass 3b (drivetrain):** gear ratio g (0 in neutral or while switching ⇒ clutch open), J_i = g·f_a·s_a/2. Engine free: ω_e* = ω_e + h(T_e(ω_e, throttle) − T_f(ω_e))/I_e (explicit torque, evaluated at step start). Clutch capacity = clutchU·clutchCapacity (manual: (1 − clutchPedal)). v* = ω_e* − Σ J_i ω*_i, K = h/I_e + Σ J_i² c_i; (τ, stuck) = solveKarnopp(v*, K, cap). ω_e⁺ = ω_e* − (h/I_e)τ. Drive torque per wheel = J_i·τ → scratchDriveTau.
4. **Pass 3 (existing final wheel update)** runs with that drive torque and the real brake torque — unchanged code. For a held wheel, if J_i·τ exceeds the brake's capacity the widget correctly unclamps; record `heldViolations` counter (diagnostic) — expected only when brake < drive.
5. Ledger (midpoint form, Note 328): engineWork += h·T_e·ω̄_e; frictionWork += h·T_f·ω̄_e; clutchHeat += h·τ·(ω̄_e − Σ J_i ω̄_i); driveWork += Σ h·J_i·τ·ω̄_i; residual = engineWork − frictionWork − clutchHeat − driveWork − ΔKE_e (per step, normalised by max(|h T_e ω̄_e|, |ΔKE_e|, 1e−12)).
6. Transmission update after the solve (auto: state machine; manual: apply gearRequest with clutch-pedal rule — shifting allowed any time, a gear change while the clutch is engaged is simply a new g next step; Karnopp then slips and books heat).
7. Engine stall: none in v1 (governor keeps it running; ω_e can still be pulled below idle while locked to slow wheels in gear — allowed, documented). No ω_e clamp anywhere.
8. Hash: `hashVehicleSystem` adds drivetrain state only when enabled. Determinism: per-vehicle work is serial in the existing order; parallel stepping unchanged.

## Snapshot
New subsystem bit 18 `ssDrivetrain` → chunk `DRVT`, tag order 27, written only when any vehicle has an enabled drivetrain: per vehicle index: enabled, all params, inputs, state (including ledger accumulators and timers). Restore must give bit-identical continuation (S82-8).

## Gates (float32 and float64 unless stated; tolerances from Note 328 numbers)
- **S82-1 free rev in neutral:** engine alone, constant throttle on one linear curve segment with b0, b1; ω_e(t) vs closed form of I ω' = a + bω: relative error ≤ 2·(|b|/I)·h·t_end bound (implicit-explicit Euler first-order); also ω_e settles at the analytic fixed point within 0.1 %.
- **S82-2 clutch engagement, wheels in air:** heat vs ½·v0²/K' relative ≤ 1e−12 f64 / 1e−5 f32; lock within 1 step of analytic; final slip = 0 exactly once stuck.
- **S82-3 locked launch on flat road through `step()`:** full 3D car (`makeFourWheelVehicle` + drivetrain fixed in 2nd gear, auto off, low throttle so clutch never slips): acceleration over a 3 s window vs Gillespie m_eff formula (including all 4 wheel inertias and I_e (g f)²; chassis pitch ignored) within 2 % and the measured error must be ≤ 1.5 × measured driven-wheel slip ratio + 0.5 %. Slipping variant (capacity 60 N m, engine ≥ launchRpm): within 1 % of C·g·f/r/(m + ΣI_w/r²).
- **S82-4 energy ledger:** per-step residual ≤ 1e−11 f64 / 2e−3 f32 over a 20 s drive with shifts; clutch heat per step ≥ −1e−9·|engine work step| f64 (round-off only); **planted control**: dropping the heat term must make the residual exceed 1e−3 in a slipping launch.
- **S82-5 open diff:** while stuck, |ω_e − Σ J_i ω_i| ≤ 1e−12·ω_e f64 after each step's final update — NOTE: the final wheel update is nonlinear only through the brake clamp, so with brakes off this must hold to round-off; left/right drive torques equal exactly; split-μ launch (left wheels μ scaled 0.1 via a low-friction ground body, right 1.0): forward thrust bounded — high-μ driven wheel drive torque equals low-μ wheel's, low-μ wheel spins faster (slip > 0.3) while high-μ slip < 0.05.
- **S82-6 auto transmission:** 0 → ~150 km/h full throttle on flat: gears 1→5 monotone, upshift count = 4, no downshift while throttle held on flat, every upshift at rpm within [shiftUpRpm − 300, maxRpm + limiterBand]; after lift-off and braking downshifts occur and gear ≥ 1 until standstill; reverse engages from standstill with throttle < 0 and the car moves backwards.
- **S82-7 adversarial sweep (end-to-end through `step()`):** mass {150 kg kart, 1300, 20000 kg truck (scaled wheels/engine/capacity)} × ratio scale {0.5, 1, 3} × I_e {0.05, 0.2, 2} × capacity {50, 300, 2000} × h {1/60, 1/240}, 10 s full throttle then hard brake: no NaN, ledger gate holds, |ω_e| ≤ 1.2·(maxRpm + band)·2π/60, chassis speed ≤ power bound sqrt(2·E_engine/m) + v0. Record per-case numbers in a table; any failure is a finding, not a tolerance tweak.
- **S82-8 determinism and snapshot:** viability scene 1/4/8 workers bit-identical hashes; snapshot at t = 10 s, restore, continue 5 s = uninterrupted run bit-identical; DRVT round-trip.
- **S82-9 compatibility:** with no drivetrain, all existing tests and stored references unchanged; test_slice50_vehicle_dynamics unchanged; bench vehicle scenes' hashes unchanged.
- **S82-10 suite and tooling:** `publish.sh run-locked -- nimble test` 0 failures; `nimble bench` (new scene `vehicle_drivetrain`) completes; `nimble verify_pkg`; `nimble bench_allocs` 0 steady allocations with a drivetrain vehicle.

## Proof-of-viability scene (`examples/drivetrain_hill_climb.nim`; trimmed copy as test)
Hatchback (`makeFourWheelVehicle` 1300 kg, FWD, `defaultHatchbackDrivetrain`, auto) on a heightfield road: 150 m flat, 200 m of +8 % grade, 20 m crest, 200 m of −8 % grade, flat run-out. 240 Hz, 60 s (14,400 steps), f32 and f64, serial and 4-worker parallel. Script: t = 0–? s full throttle from rest (auto launch); at the crest throttle 0, no brake (engine braking descent); on the run-out brake 1.0 to standstill.
Record and judge:
1. No NaN / no blow-up; chassis stays upright (|roll|, |pitch| < 15°).
2. 0–100 km/h time if reached on the flat/grade (else speed at the grade foot): must exceed the power bound m·v²/(2·P_max) with P_max from the curve.
3. Shift log (time, from→to, rpm); no hunting on the grade (≤ 2 shifts per 10 s while climbing).
4. Grade climb: speed settles, engine power ≈ m g v sinθ + losses (report the ratio; sanity range 1.0–2.0).
5. Descent on engine braking: speed variation over the last 5 s of descent < 3 % (steady); report the gear and speed.
6. Ledger: residual max; total clutch heat (launch + shifts); clutch heat > 0 and plausibly small vs engine work (report %).
7. Stop: standstill reached, no creep/jitter after stop (|v| < 0.01 m/s over last 2 s) — engine idling with clutch open (auto at standstill disengages: u→0 below idle+margin with brake held — specify in widget: launch rule also disengages when rpm < idleRpm·1.05 and wheel speed ≈ 0).
8. Determinism: serial = parallel, rerun bit-identical.
Second, cheaper regression scene: split-μ launch (S82-5) 5 s.

## Build order (cycle 327)
1. Widget `universal-drivetrain-nim` (create, implement, tests, example, validate, checkin) and install.
2. Tire widget spinCompliance field (bump, validate, checkin, reinstall) — or fallback.
3. drivetrain.nim + Vehicle field + world_drivetrain.nim + factoring of pass 3 kinematics (run test_slice50 + references immediately: S82-9 first).
4. Gates S82-1..8 in `tests/test_slice82_drivetrain.nim` (f32+f64).
5. DRVT snapshot.
6. Example + bench scene; full suite via publish.sh run-locked; vault note with all numbers.
If time runs out: commit WIP on a branch `slice82-wip` (not main) with a vault note listing what is green.
