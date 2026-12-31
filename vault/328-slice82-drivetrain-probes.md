# 328 — Slice 82 probes (Cycle 325, Slot 1, Even Creative Track): Karnopp clutch over the driveline Jacobian

Date: 2026-12-31 (11:43–12:20 EST). Publisher at wake start: stage `pushed`, nothing pending, no test run live. Probes only (no full suite).

Files: `vault/prototypes/cycle325/probe_drivetrain.nim` (P1–P3), `lin_check.nim`, `lin_check2.nim`; full output in `probe_output.txt`. Built with `nim c -d:release` (Nim 2.4.4, project config.nims so `-ffp-contract=off`). The tire is the real widget `stepRelaxationAndWheelSpin` from `src/cg/universal_vehicle_tire3d_nim` (defaultPassengerTire, cRoll set to 0 for P3).

## P1 — two-inertia engagement on lifted wheels (draft S82-2)
I_e = 0.2, two wheels I_w = 1.2, g = 3, f = 4 (J_i = 6), capacity C = 250 N m, engine at 300 rad/s, wheels at rest, no engine torque.
- Heat: 692.307692 J vs analytic ½·v0²/K' = 692.307692 J; relative error 1.6e−16 (f64, h = 1/60) / 3.3e−16 (1/240); f32 0 and −8.8e−8.
- KE ledger residual (KE0 − KE1 − heat)/KE0: −3.0e−16 / −7.2e−16 f64; 1.0e−7 / 2.2e−7 f32. Final slip exactly 0 (true lock).
- Lock time: discrete 0.03333 s (h = 1/60) and 0.02083 s (1/240) vs analytic 0.01846 s — 0.89 and 0.57 steps late, i.e. the stick step is the first step whose start lies past the analytic lock time. Gate: lock within 1 step.
- The discrete heat h·τ·(v* + v⁺)/2 telescopes to exactly v0²/(2K'), as derived in Note 327.

## P2 — spin compliance of the widget is linear in drive torque (OQ-S82-1)
48 cases (vx 0.5–40 m/s, slip −0.2…0.3, Fz 1000–8000 N), brake off, drive torque 0 / 200 / −350 N m: worst relative difference between the two compliance estimates 5.5e−14 (f64), 2.6e−5 (f32). By inspection of the widget: `wNext = ω + h(τ_drive − Fx·r − τ_RR)/denomW` with `denomW = I_w + h·r·dFx/dω` and nothing else depending on τ_drive before the Coulomb brake clamp. So c_i = h/denomW exactly, up to the brake clamp. **Answer:** expose `denomW` (or c_i) as an extra output; results unchanged. Plan: widget minor bump with a new func or an `out` field in TireOutput (field addition keeps call sites; check the BWR path in world.nim computes its own denomW already).

## P3 — 1-D car launch, real tires, Karnopp clutch (draft S82-3, OQ-S82-3)
1300 kg, 4 wheels (2 driven, open diff), r = 0.32, I_w = 1.2, I_e = 0.2, g·f = 12, start 5 m/s, 6 s, acceleration measured between t = 2 and 5 s. Per substep: free tire updates with drive 0, compliance from a drive = 1 N m call, Karnopp solve, final tire update with the real drive torque.

Locked driveline (C = 2000 N m, never slips):
| T_e | h | a f64 | a f32 | Gillespie | rel err f64 / f32 | tire slip |
|---|---|---|---|---|---|---|
| 50 | 1/60 | 1.14916 | 1.14278 | 1.15163 | −0.21 % / −0.77 % | 0.96 % |
| 50 | 1/240 | 1.14765 | 1.15083 | 1.15163 | −0.35 % / −0.07 % | 1.08 % |
| 150 | 1/60 | 3.42783 | 3.40880 | 3.45489 | −0.78 % / −1.33 % | 3.5 % |
| 150 | 1/240 | 3.42614 | 3.43568 | 3.45489 | −0.83 % / −0.56 % | 3.7 % |
Gillespie a = T_e·g·f/r / (m + (4 I_w + I_e (g f)²)/r²). The shortfall scales with tire slip (the wheels must also accelerate their growing slip), so the S82-3 tolerance should be about 1.5 % or slip-scaled, not a fixed 0.1 %.

Slipping clutch (T_e = 150): with the engine decoupled the expected acceleration is C·g·f/r / (m + 4 I_w/r²):
- C = 60: expected 1.6705; measured 1.66963 / 1.66780 f64 (−0.05 % / −0.16 %), f32 1.66035 / 1.67247.
- C = 100: expected 2.7842; measured 2.78067 / 2.77910 f64 (−0.13 % / −0.18 %).
- Clutch heat per step ≥ 0 except round-off (f64 min −1.2e−13 J, f32 min −1.1e−3 J vs ~10² J per step); totals 4.17e5 J (C = 60) and 2.58e5 J (C = 100). With no rev limiter in the probe the engine runs away to ~2890 rad/s — expected; the build's limiter must cut torque.
- When locked, total heat is round-off: f64 |Σ| ≤ 1.2e−9 J; f32 ≤ 0.66 J over 6 s (vs ~10⁵ J of engine work).

**OQ-S82-3 answer:** the ledger closes exactly in the midpoint-power form, with every work term evaluated at the step-average speeds: engine work h·T_e·ω̄_e − clutch heat h·τ·(ω̄_e − Σ J_i ω̄_i) − drive work Σ h·J_i·τ·ω̄_i = ΔKE_e (identity, since ½I(ω⁺² − ω²) = ω̄·IΔω). Residual relative to ΔKE_e: f64 ≤ 3.2e−13, f32 ≤ 1.1e−4 when slipping, ≤ 7.2e−4 when locked (ΔKE_e small). The wheel side is closed the same way by defining tire work as the residual impulse I_w Δω − drive − brake impulses, at ω̄. Clutch heat with this definition is ≥ 0 to round-off in every probe. For the gate, normalise residuals by the step's engine work, not ΔKE_e.

## Lesson (probe bug, worth remembering)
The first P3 run looked wildly unstable (a off by 70–120 %, negative heat). Cause: Nim is style-insensitive, so a loop-local `var stS` (free tire states) was the same identifier as the outer `sts` (tire states) and shadowed it; the real state never advanced. Renamed to `stFree`. Engine code must avoid near-duplicate names that differ only in case after the first letter.

## Still open
- OQ-S82-2 (brake + clutch): the widget applies the brake clamp after the drive torque. Proposal for the spec: compute ω* with brake but no drive; for a wheel the brake holds at 0 (|ω_pre| ≤ dBrake), use compliance 0 in K (the brake absorbs the drive torque up to its capacity) and re-check after; one pass plus a capacity check. Probe next wake if time allows.
- OQ-S82-4/5 unchanged.

## Cartograph
No change from Note 327: no drivetrain or stick–slip widget in `.cartograph/library`. The probe reuses universal-vehicle-tire3d-nim as is; build wake extracts universal-drivetrain-nim and bumps the tire widget to expose spin compliance.

Next (cycle 326, Slot 2): spec freeze — module layout, API, gate tolerances from these numbers, viability scene details, brake handling.
