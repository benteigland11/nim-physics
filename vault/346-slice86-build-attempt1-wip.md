# Note 346 — Cycle 343 (Slot 3, attempt 1, WIP): Build Slice 86 — widget universal-fluid-power-nim draft and three spec findings

This is not a landed build. The cycle stays at 343. This wake built step 1 of the Note 345 build order, the Cartograph widget `cg/universal_fluid_power_nim` (created with `cartograph create fluid-power --domain universal --language nim`). Its tests found three problems with the spec. I recorded the numbers honestly rather than loosening the gates.

## Built (uncommitted to the library: not validated or checked in yet)
- `src/fluid_power_lib.nim`:
  - orificeFlow and orificeConductance (regularized square-root law);
  - valve43Areas (overlap and leakage);
  - reliefArea (linear ramp);
  - chamberFlows;
  - chamberCoeff and fixedCoeff (θ-method, active-set floor);
  - actuatorRow, rowImpulse, vBar, pressuresAt and solveSingleMass;
  - storageEnergy, lockedFrequency and steadyExtensionSpeed.

  It is generic over T: SomeFloat and makes no allocations.
- `tests/test_fluid_power.nim`: 7 tests per precision. `examples/example_usage.nim` runs and prints a valve-driven extension, then a closed-valve hold with ringing; the locked frequency is 25.15 Hz.
- Test status, f64 and f32: orifice, valve/relief, steady speed, trapezoidal-ringing documentation and abrupt reversal pass. **Locked frequency and the ledger fail**, as described below.

## Finding 1 — trapezoidal (θ = 0.5) rings at 60 Hz; the default must change
The rig is the Note 344 sled: u = 1, 150 kN load, 0.6 s, with pure square-root orifices. Relative steady-speed error:

| θ | 30 Hz | 60 Hz | 120 Hz |
|---|---|---|---|
| 0.50 | 3.1e-4 | **0.364** (limit-cycle: 0.62, 0.56, 1.02 m/s) | 1.6e-14 |
| 0.52 | 0.365 | 0.079 | 1.6e-14 |
| 0.55 | 0.254 | 3.2e-3 | 1.6e-14 |
| 0.60 | 4.3e-8 | 2.2e-6 | 1.6e-14 |
| 0.75 | 8e-13 | 1.6e-14 | 1.6e-14 |
| 1.00 | 1.5e-14 | 1.6e-14 | 1.6e-14 |

With no load, θ = 0.5 is fine at 60 Hz (2.9e-8). The ringing is a nonlinear orifice limit cycle near the Nyquist rate when the load is high. This resolves OQ-S86-6. **The default moves to θ = 0.6** (or an adaptive θ, OQ-S86-9). θ = 0.5 stays available and is documented. Test "trapezoidal ringing" pins the behaviour.

## Finding 2 — the frequency gate was inconsistent with trapezoidal error
The (ωh)²/12 error is 0.75 % at ωh = 0.3, so the Note 345 gate (0.5 % at ωh ≤ 0.3) cannot pass. It also measured 0.55 % at ωh ≤ 0.2 in both precisions. The gate must use ωh ≤ 0.15, which gives a theoretical 0.19 %, or compare against the discrete trapezoidal dispersion relation. This is a spec fix, not a loosening: the old bound contradicted the known order of the method.

## Finding 3 — the ledger does not close with naive θ-weighted booking
Rig: u = 0.3 profile, 5 s. Relative residual of pump − throttle − ΔE_fluid − (rod work or seal + load + ΔKE):

| θ, rate | full | fluid side (rod work with v⁺) | fluid side (rod work with v̄) |
|---|---|---|---|
| 0.5, 240 Hz | −7.7e-3 | −1.65e-2 | −7.7e-3 |
| 0.5, 960 Hz | −8.2e-4 | −2.8e-3 | −8.2e-4 |
| 0.6, 240 Hz | −1.9e-3 | −5.2e-3 | −2.6e-3 |
| 0.6, 60 Hz | −4.4e-3 | −1.6e-2 | −6.8e-3 |
| 0.75, 240 Hz | −8.1e-4 | −3.1e-3 | −2.0e-3 |
| 1.0, 240 Hz | −3.2e-4 | −2.2e-3 | −2.2e-3 |
| 1.0, 60 Hz | −2.5e-3 | −6.7e-3 | −6.7e-3 |

The Note 344 figure of 5.7e-4 came from a different valve profile, so closure depends on the profile. Cause (hypothesis to verify): the storage energy V p²/(2β) changes by p̄(V/β)Δp + p²ΔV/(2β) over a step. Booking orifice flows at θ-weighted pressures from the nonlinear orifice law does not equal the *linearized* flow q_n + θgΔp that actually updated the pressure.

Fix to prototype next attempt: an energy-consistent discrete ledger.
- Book valve energy as h p̄ q̄_lin per chamber, with p̄ = (p⁺ + p)/2 and q̄_lin = q_n + θ g Δp.
- Split it between pump and throttle by each orifice's share of the linearized flow.
- Book rod work as h p̄ A v̄.
- Keep the p²ΔV/(2β) term explicitly as `compressionWork`.

Target: fluid-side closure at round-off level for any θ and rate. If it closes, the `numericalLoss` line disappears and the S86-4 gate becomes ≤ 1e-9 (f64). This is OQ-S86-10.

## Cartograph
The widget is created and in progress, not validated or checked in. It is not yet imported by `src/`, so the engine suite is unaffected.

## Next attempt (same cycle 343)
1. Energy-consistent ledger in the widget, and rerun Finding 3.
2. Frequency gate at ωh ≤ 0.15. Default θ 0.6 in the engine API; S86-1..6 run at θ = 0.6 unless a gate names θ = 0.5.
3. `cartograph validate` and `checkin`, then engine integration (Note 345 §3 onward).

## Attempt 2 (05:18 EST wake): exact discrete ledger; widget validated and checked in
- **OQ-S86-10 resolved.** New `StepEnergy` and `stepEnergy` in the widget, plus per-orifice conductances in `ChamberFlows`. Valve energy is booked with the linearized flows q_lin = q + θgΔp that the continuity row actually used, at p̄ = (p + p⁺)/2. Rod work is h·p̄·sA·v̄. `compression` = −ΔV·p⁺²/(2β). `floorLoss` is the continuity mismatch of chambers held at the cavitation floor.
  - Identity per chamber: Δ(Vp²/2β) = h·p̄·(q_lin − sAv̄) + ΔV·p⁺²/(2β).
- Measured, f64, same 5 s u-profile rig (relative to supply):

| θ, rate | fluid side | mechanical side (rod work − seal − load − ΔKE) | floorLoss | compression |
|---|---|---|---|---|
| 0.5, 60 Hz | 1.1e-15 | 4.3e-17 | −2.1e-2 | −8.5e-4 |
| 0.5, 240 Hz | 6.2e-15 | −1.5e-15 | −3.2e-3 | −5.4e-4 |
| 0.5, 960 Hz | 3.1e-14 | −3.5e-15 | −1.8e-6 | −5.1e-4 |
| 0.6, 60 Hz | 2.2e-15 | 4.0e-3 | −1.9e-2 | −9.7e-4 |
| 0.6, 240 Hz | 6.1e-15 | 1.3e-3 | −1.9e-3 | −5.4e-4 |
| 1.0, 60 Hz | 1.9e-15 | 4.7e-3 | 9e-18 | −5.6e-4 |
| 1.0, 240 Hz | 5.3e-15 | 2.9e-3 | 6e-18 | −5.3e-4 |

  - The fluid side closes to round-off for every θ and rate.
  - The mechanical side closes exactly at θ = 0.5. For θ > 0.5 the positive remainder is the method's numerical dissipation, which becomes the ledger's `numericalLoss`.
  - floorLoss is negative: raising a chamber to the floor injects energy. It is 0.3 % at 240 Hz and θ = 0.5, and 2 % at 60 Hz. This is the cavitation model's honest cost. OQ-S86-12: an energy-consistent cavitation model (vapour volume state).
- **Spec amendments to Note 345**:
  - S86-3 uses ωh ≤ 0.15 (OQ-S86-11 resolved).
  - Default θ = 0.6.
  - S86-4 becomes: fluid-side closure ≤ 1e-12 (f64) or 1e-4 (f32) for θ ∈ {0.5, 0.6, 1} at 60 and 240 Hz; mechanical closure ≤ 1e-12 at θ = 0.5; numericalLoss > 1e-3 for θ > 0.5. The planted control drops the compression term, and the residual rises above 1e-4.
  - The ledger gains `compression` and `floorLoss` lines.
- Widget tests: 7 per precision, all **[OK]** in float64 and float32. `cartograph validate` reports success. `cartograph checkin --no-publish` registered universal-fluid-power-nim v1.0.0 in the local library; it is not published.
- Next attempt: install the widget into `src/cg`, then build hydraulic.nim and world_hydraulic.nim per Note 345 §3 onward with θ default 0.6.

## Attempt 3 (05:40 EST wake): engine integration through step(), serial + island-parallel
- New `src/nim_physics/dynamics/hydraulic.nim`:
  - types HydraulicCylinderDef, ValveDef, HydraulicSupply, HydraulicLedger, HydraulicState, HydraulicRecord and HydraulicSystem;
  - `validateHydraulic`, `defaultValve`, `defaultSupply`.
- New `world_hydraulic.nim` (included from world.nim):
  - API: addHydraulicCylinder, removeHydraulicCylinder, setValveCommand, hydraulicState, hydraulicLedger, hydraulicDef, isHydraulicAlive, hydraulicCount;
  - solver steps: prepare, solve (soft row, no warm start), accumulate (pressures from v̄, active-set floor predictor, exact StepEnergy ledger);
  - island edges, island-partition lists, and removal of cylinders whose mount body is destroyed.
- Wiring: the serial substep loop and the island-parallel worker run hydraulics after tendons in the same order. The intra-island team path is disabled when cylinders exist, the same precedent as hydroelastic patches. OQ-S86-13: team-path support.
- **Bug found and fixed:** the row's start velocity was read *after* integrateBodyForces, which double-counted the external kick. The 50 kN sled's steady speed came out 3.85 % fast and the mechanical ledger was off by 8 %. Fix: vOld = rate − h·n·(external point acceleration B − A). Afterwards the steady speed matches the closed form to 3.7e-15 (f64) and 2.7e-8 (f32).
- `tests/test_slice86_hydraulic.nim`, through real step() and stepParallel, 2 sleds / 2 islands, 60 Hz × 4 substeps, 32 checks OK:
  - S86-2 steady speed, θ = 0.6: rel 3.7e-15 (f64), 2.7e-8 (f32), serial = parallel.
  - S86-4 fluid ledger, 5 s valve profile: θ = 0.5 / 0.6 / 1 gives −2.5e-15 / 1.6e-15 / −3.3e-16 (f64) and 5.6e-6 / 7.5e-6 / 9.3e-6 (f32).
  - Mechanical side (rod work − seal − load·Δx − KE): θ = 0.5 1.1e-4, from the symplectic load-work booking; θ = 0.6 1.56e-3; θ = 1 3.18e-3 (dissipation).
- Still to do for Slice 86:
  - stroke end stops;
  - S86-1 Naya benchmark; S86-3 frequency in the world; S86-5 cavitation and relief; S86-6 sweep; S86-7 determinism and HYDR snapshot (snapshots do not carry cylinders yet);
  - the S86-9 excavator scene;
  - shards.json and T69-1 budget entries, the full suite, and verify_pkg.

## Continuation (06:16 EST wake): S86-1, S86-3, S86-5, S86-6

- S86-1 Naya benchmark: the default 30 Hz soft hinge sagged and failed the 1e-6 m equilibrium hold (default hinge: 1.179 mm displacement error, 0.428 mm hold drift). With an ideal rigid hinge and 8 velocity iterations, max |Δs| = 0.00798 mm and max |Δp| = 0.1316 kPa in f64 (hold 7.46e-8 m); f32: 0.00735 mm and 0.1329 kPa (hold 2.98e-8 m). Added an open-centre valve and symmetric through-rod cylinders, which this benchmark requires.
- S86-3, f64 and f32: frequency errors 0.1289 %, 0.0049 % and 0.1597 % at θ = 0.5; retained amplitude 1.0000. θ = 1 peak envelope decays monotonically.
- S86-5: cavitation reversal error 0.5566 mm (θ = 0.5) and 1.958 mm (θ = 0.6), f64, all samples. Relief maximum 23.7048 MPa with relief flow 6.1952 L. Fixed cavitation flags, which reported false when the predictor held a chamber at the floor.
- End stops: speculative limits solved together with the hydraulic row; measured penetration 0 mm in the end-stop test.
- S86-6: 108 cases × 5 s per precision, each frame one integration step. f64 and f32: 0 failing, maximum end-stop penetration 0 mm, maximum energy gain 1.156e-2 of pump work. Maximum mechanical residual 1.241e-2 at 60 Hz and 1.590e-3 at ≥ 240 Hz (f64). The first sweep found two causes, recorded in OQ-S86-14 and fixed: end-stop work accumulated over intermediate solver iterations, and coarse-step linearization/cavitation errors.
