# 327 — Slice 82 research (Cycle 324, Slot 0, Even Creative Track): engine, clutch, gearbox and differential drivetrain for vehicles

Date: 2026-12-31 (11:14–11:40 EST). Publisher status at wake start: stage `pushed` (verified bc0a474 is an ancestor of remote main 756745c), 14 local commits unpushed (Slice 81 work, normal until the nightly push). No test run live. `last_nightly_push` 2026-12-31T01:47:30-05:00 (< 26 h), so no publish started.

## Question
Build Slice 82 is even, so it is a Creative slice. Note 200 (Slice 50) listed "engine torque-curve / automatic gearbox + clutch model" as a creative follow-up to vehicle dynamics. Today the engine has no drivetrain: `world.nim` (~line 5462) applies `throttle * maxDriveTorque * driveRatio` straight to each axle and splits it with `evalDifferential`. There is no engine speed, no gear, no clutch, no engine braking, and drive torque does not fall with road speed, so a car's acceleration never tapers and power is unbounded (P = T·ω grows with wheel speed). Question: what drivetrain model gives game-grade behaviour (launch, shifts, engine braking, split-μ) while keeping an exact energy ledger, determinism and the existing wheel-spin solve?

## Existing code (read this wake)
- `src/nim_physics/dynamics/vehicle.nim` (129 lines): `VehicleControls` (throttle, brake, handbrake, steer, maxDrive/Brake/HandbrakeTorque), `AxleConfig` (diffKind, diffLockFactor, torsenBias, driveRatio, brakeRatio), per-wheel `WheelState.omega`, `hashVehicleSystem`.
- `world.nim` ~5450–5575: per axle, drive torque split by `evalDifferential` into `scratchDriveTau`; per wheel, Pacejka path calls `stepRelaxationAndWheelSpin` (widget universal-vehicle-tire3d-nim, linearized implicit spin update plus exact Coulomb brake clamp) or the Bekker–Wong–Reece path does its own implicit update with `denomW = iW + h·dTw/dω`.
- Widget `evalDifferential` (dkOpen/dkLimitedSlip/dkTorsen) is a torque split only; it has no kinematic link between the two wheels and the driveline.

## Reference engines
- **Jolt** `WheeledVehicleController::PostCollide` (fetched 2026-12-31 from github.com/jrouwe/JoltPhysics master, `Jolt/Physics/Vehicle/WheeledVehicleController.cpp`): engine inertia `mInertia` (default 0.5 kg m²), normalized torque curve vs RPM (`VehicleEngine.h`), damping `dω/dt = −c ω`. The clutch is **viscous**: `tc = S·(ωe − Σ R_j ω_j / N)` with `S = clutchFriction · mClutchStrength` (default 10 kg m² s⁻¹). Engine and N driven wheels are solved together by implicit Euler with an (N+1)×(N+1) Gaussian elimination; tire torque is estimated from the previous frame's longitudinal lambda. RPM is clamped to [minRPM, maxRPM] (`ClampRPM`) — a clamp that adds or removes energy. Auto transmission (`VehicleTransmission.h`): gear ratios {2.66, 1.78, 1.3, 1.0, 0.74}, reverse −2.90, shift up 4000 rpm / down 2000 rpm, switch time 0.5 s, clutch release 0.3 s, latency 0.5 s; no upshift while a driven wheel slips (> 0.1) or RPM is falling. Multi-differential torque split with a limited-slip ratio between differentials.
- **Bullet** `btGearConstraint` couples two body angular velocities with a ratio (already cited in Note 293); no engine model.

## Theory and citations
1. Powertrain chain and equivalent mass: Gillespie, *Fundamentals of Vehicle Dynamics* (SAE, 1992), Ch. 2 (acceleration performance): torque passes engine → clutch → transmission (ratio N_t) → driveshaft → final drive (N_f) → wheels, each stage subtracting I·α of its inertia (e.g. T_d = (T_c − I_t α_e) N_t). Combined: the effective mass is m + (I_w + I_d N_f² + I_e N_t² N_f²)/r² (rotational inertia reflected through the ratios). This gives an analytic acceleration for a locked driveline with no tire slip. (Equation chain seen in a copy of Ch. 2 found by web search 2026-12-31; page number not recorded.)
2. Stick–slip friction in time-stepped simulation: Karnopp, D. "Computer Simulation of Stick-Slip Friction in Mechanical Dynamic Systems", *ASME J. Dyn. Sys., Meas., Control* 107(1):100–103, 1985. Stick if the torque needed to keep zero relative velocity is within capacity; otherwise slide at ± capacity. This is the clutch model chosen here.
3. MathWorks, "Build a Clutch Lock-Up Model" (Simulink example, mathworks.com/help/simulink/slref/building-a-clutch-lock-up-model.html): two-inertia clutch with separate slip and locked states and a lock-up/break-away test; used as a cross-check for the analytic engagement case.

## Proposed model (to be probed in cycle 325)
State per vehicle: engine speed ω_e (inertia I_e), gear index (−1 reverse, 0 neutral, 1..n), clutch engagement u ∈ [0,1], shift timers, plus the existing wheel ω_i.

**Driveline Jacobian.** For each driven axle a with open differential, torque split fraction s_a between axles (Σ s_a = 1) and final drive f_a, define for each wheel i on axle a: J_i = g · f_a · s_a / 2 (g = current gear ratio). Clutch output speed ω_d = Σ_i J_i ω_i; wheel torques τ_i = J_i τ_c. Then τ_c ω_d = Σ τ_i ω_i exactly, so ideal gears and differentials are lossless by construction (the power identity is a planned gate). For one open axle this is the textbook ω_c = (ω_L + ω_R)/2 with equal torques.

**Clutch solve per substep (Karnopp, implicit):**
- Free update without clutch: engine ω_e* = ω_e + h (T_e(ω_e, throttle) − T_fric(ω_e)) / I_e; each wheel's free ω_i* from the existing tire/brake update with drive torque 0, and its spin compliance c_i = ∂ω_i⁺/∂τ_i = h / (I_w + h·∂τ_tire/∂ω) (the linearized implicit denominator already used in both wheel paths).
- Slip before clutch: v* = ω_e* − Σ J_i ω_i*. Effective compliance K = h/I_e + Σ J_i² c_i.
- Stick torque τ_s = v*/K. If |τ_s| ≤ u·C (C = clutch capacity, N m): τ_c = τ_s, locked (v⁺ = 0). Else τ_c = sign(v*)·u·C, slipping.
- Apply: ω_e⁺ = ω_e* − (h/I_e) τ_c; ω_i⁺ = ω_i* + c_i J_i τ_c.
- O(N), no matrix inversion, and it really locks (Jolt's viscous clutch always slips a little and needs an (N+1)² solve).
- **Exact discrete clutch heat** (no tire Jacobian, c_i = h/I_w): ΔKE_rot = −h τ_c (v* + v⁺)/2, so heat D = h τ_c (v* + v⁺)/2 ≥ 0 because v⁺ lies between 0 and v*. With the tire Jacobian the identity is in the Ĩ_i = I_w + h k_i metric; OQ-S82-3 checks which ledger form closes.
- Brake is a second Coulomb element on the same wheel. Order clutch → brake clamp, 2 Gauss–Seidel passes; OQ-S82-2 measures whether 1 pass is enough.

**Engine.** Piecewise-linear normalized torque curve vs RPM (like Jolt), friction torque T_fric = b0 + b1 ω_e (engine braking when throttle = 0), rev limiter by torque cut above maxRPM (no speed clamp), idle governor that raises effective throttle below idle RPM (no speed clamp). Optional stall: off by default; with u = 1 and ω_e driven below a stall RPM the engine stops (T_e = 0). No clamp of ω_e, so the energy ledger stays exact (honest difference from Jolt's ClampRPM).

**Transmission.** Manual (user sets gear and clutch pedal u) or Auto: Jolt-style thresholds (shift up/down RPM, switch time with u = 0 and no engine torque to wheels, release ramp u: 0 → 1, latency, no upshift while a driven wheel's slip ratio > 0.1 or RPM falling). Launch: in auto from standstill the clutch ramps with engine RPM between idle and a launch RPM (centrifugal-clutch style) so the car can pull away without stalling.

**Integration.** Opt-in `Vehicle.drivetrain: Drivetrain[T]` (`enabled = false` by default). When disabled, the current torque path runs unchanged, so every stored reference and hash must stay identical (gate). When enabled, `throttle` drives the engine instead of `maxDriveTorque`, and the per-axle `evalDifferential` split is replaced by the Jacobian J (open) — LSD/Torsen as torque bias across the two wheels is OQ-S82-4.

## Cartograph search (this wake)
- `.cartograph/library/universal` (61 widgets): grep of every `widget.json` for drivetrain|clutch|gearbox|transmission|stick-slip → only `universal-vibro-panel3d-nim` (an unrelated "transmission" loss term). No drivetrain or stick–slip widget exists. `.cartograph/departments/` has only `woodworking`; no physics department.
- Reuse: `universal-vehicle-tire3d-nim` (wheel spin, brakes, tires; needs to report spin compliance, minor version bump — OQ-S82-1), `universal-fp-state-hash-nim` (hash drivetrain state), `universal-binary-codec-nim` (snapshot section DRVT).
- Extract (build wake): new widget `universal-drivetrain-nim` — pure generic T: torque curve evaluation, Karnopp clutch solve over a Jacobian, auto-shift state machine, discrete heat ledger. No engine types; the engine's `world.nim` only gathers ω*, c_i and applies results.

## Draft gates (frozen in cycle 326)
- S82-1 free-rev in neutral: ω_e(t) against the closed-form solution of I_e ω' = T0 + T1 ω − b0 − b1 ω on one linear curve segment; implicit-Euler error bound from h.
- S82-2 clutch engagement on lifted wheels (no tire): lock time I_eff·Δω/C and heat ½ I_eff Δω² (I_eff = I_e I_r/(I_e + I_r), I_r = Σ I_w / ΣJ²... per Jacobian) within 1 % and lock time within 1 step.
- S82-3 locked-driveline launch on flat high-μ road at low torque: acceleration vs Gillespie equivalent-mass formula, tolerance set by measured tire slip (target ≤ 3 %).
- S82-4 energy ledger per step: engine work − friction − clutch heat − brake work − tire work = ΔKE_rot (f64 ≤ 1e−9 relative, f32 ≤ 1e−4), with a planted control (drop the heat term → must fail).
- S82-5 open-diff kinematics while locked: Σ J_i ω_i = ω_e to round-off; equal torques left/right; split-μ launch (μ 0.1 left / 1.0 right): high-μ wheel torque equals low-μ wheel torque (classic open-diff limit).
- S82-6 auto shift: WOT 0→top speed: gears increase monotonically, no hunting (shift count ≤ n−1 + bound), RPM stays within [shiftDown − margin, maxRPM].
- S82-7 adversarial sweep: gear ratio 0.5–5, I_e 0.05–2 kg m², C 50–2000 N m, vehicle mass 150 kg (kart) to 20 t (truck), h 1/60 and 1/240: no NaN, ledger holds, |ω| bounded.
- S82-8 determinism: serial == parallel 1/4/8 workers bit-identical; snapshot rollback through DRVT bit-identical; drivetrain disabled → all existing references unchanged.
- S82-9 full suite via `publish.sh run-locked -- nimble test`, bench, verify_pkg, bench_allocs (0 steady allocations).

## Proof-of-viability scene (draft)
"Hatchback launch, hill climb and descent": 1300 kg car, ~100 kW engine curve, 5-speed auto, on a heightfield with an 8 % grade, 240 Hz, 60 s simulated (14,400 steps), f32 and f64, serial and parallel:
1. Standing WOT launch, auto upshifts to 4th; record 0–100 km/h time, shift times and RPMs, peak clutch heat.
2. Climb the grade, lift off over the crest, descend on engine braking (no brake) — record steady descent speed per gear.
3. Hard stop on the flat.
Judge: no NaN; energy ledger residual; the 0–100 time must exceed the power bound m v²/(2 P_max) (≈ 5.0 s for these numbers) and be in a sensible range for the power; descent speed must be steady (engine braking balances the grade); bit-identical reruns.
Second scene (cheap, regression candidate): split-μ launch, open diff vs locked axle.

## Open questions
- OQ-S82-1: expose wheel spin compliance from `stepRelaxationAndWheelSpin` (and the BWR path) without changing its results; confirm it is exactly linear in drive torque between brake-clamp events.
- OQ-S82-2: clutch/brake Gauss–Seidel ordering and pass count.
- OQ-S82-3: which ledger form closes exactly when the tire Jacobian is in the wheel update.
- OQ-S82-4: LSD/Torsen as bias on top of the open Jacobian, and its power identity.
- OQ-S82-5: auto clutch launch logic without stalling on a grade (and roll-back on a hill start).

Next (cycle 325, Slot 1): probes in `vault/prototypes/cycle325/` for OQ-S82-1..3 (two-inertia clutch analytic, ledger closure, spin compliance from the widget).
