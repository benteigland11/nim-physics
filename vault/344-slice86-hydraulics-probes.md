# Note 344 — Cycle 341 (Slot 1): Slice 86 probes — hydraulic soft-row scheme, cavitation, ledger, closed forms (Even Creative Track)

Follows Note 343. Probe: `vault/prototypes/cycle341_hydraulic_probes.nim`. It models a generic 1-DOF linear actuator: piston area 0.0126 m² with annulus 0.0069 m² (asymmetric), 1 m stroke, 2e-4 m³ dead volume per chamber, β = 1.2e9 Pa, C_d = 0.67, ρ = 850, p_P = 20 MPa, p_T = 0.2 MPa, valve area 1.2e-4 m² (P→A/B→T for u > 0), viscous seal 2e4 N s/m, load 50 kN. Reference: RK4 at h = 1e-6 s with a rate-clamp cavitation floor.

I also tested a θ-method form of the soft row. The derivation is at the end. θ = 1 is the Note 343 backward-Euler row, and θ = 0.5 is trapezoidal.

## P1 — Abrupt full valve reversal (cavitation), errors outside 20 ms switch windows
Profile: extend 0.3 s at u = 1, reverse to u = −1 for 0.1 s, hold, then retract at u = −0.5. Stroke stayed in range (reference x ∈ [0.50, 0.82] m). The reference's minimum chamber pressure was −0.2 to −0.7 kPa, so the floor engages.

| mass | scheme | 240 Hz | 960 Hz | 3840 Hz | 15360 Hz |
|---|---|---|---|---|---|
| 2 t | BE, post-clamp | 7.18 mm | 3.02 | 1.06 | 0.31 |
| 2 t | BE, active-set | 7.07 | 2.96 | 1.02 | 0.30 |
| 2 t | θ = 0.5, post-clamp | **3.06** | **0.16** | 0.15 | – |
| 20 t | BE, post-clamp | 13.07 | 7.39 | 2.92 | 0.86 |
| 20 t | BE, active-set | 10.57 | 5.97 | 2.36 | 0.70 |
| 20 t | θ = 0.5 | **4.41** | **1.31** | 0.39 | – |
| 60 t | BE, post-clamp | 29.18 | 14.28 | 4.55 | 1.23 |
| 60 t | BE, active-set | 27.18 | 13.11 | 4.09 | 1.10 |
| 60 t | θ = 0.5 | **4.97** | **1.12** | 0.37 | – |

- The active-set floor (a chamber below p_vap is fixed at p_vap, and the 1-DOF row is re-solved, at most 3 passes) is 1–20 % better than clamping after the solve. It is never worse, and it is the physically consistent form, so the build uses it. Both converge at first order under BE.
- The Cycle 340 rise at 15,360 Hz did **not** reproduce here: this rig converges monotonically. OQ-S86-3 therefore changes from "the floor causes drift" to "the Naya-rig anomaly is unexplained". The hunch is the frozen-geometry θ(s) nonlinearity at tiny h, or RK4 reference error in that case. It needs re-checking with the θ = 0.5 row.
- **θ = 0.5 cuts the error 2–6× at 240 Hz and 9–18× at 960 Hz.**

## P2 — Energy ledger: pump = throttling + ΔE_fluid + seal + load + ΔKE
Run: u = 0.3 profile, 5 s, active-set floor for BE. Storage is V p²/(2β) under constant β. The orifice terms are evaluated at θ-weighted pressures.

| θ | 60 Hz | 240 Hz | 960 Hz |
|---|---|---|---|
| 1.0 | rel 1.84e-2 | 1.41e-2 | 7.02e-3 |
| 0.5 | rel 1.98e-2 | **5.71e-4** | **3.45e-4** |

Pump work is about 36.9 kJ, and most of it is lost to throttling (about 33.9 kJ). BE dissipates about 1.4 % of pump work numerically at 240 Hz without booking it. θ = 0.5 closes to 6e-4 at 240 Hz. At 60 Hz both are about 2 %, which the ledger must book as a `numericalLoss` line, as the drivetrain ledger does.

## P3 — Steady extension speed vs the closed form (u = 1, pure sqrt orifice)
Closed form: A_A v = C_d a sqrt(2(p_P − p_A)/ρ), A_B v = C_d a sqrt(2(p_B − p_T)/ρ), and p_A A_A − p_B A_B = F_L + c v.
- Loads 0 / 50 / 150 kN give v = 1.215724 / 1.081207 / 0.747960 m/s.
- The simulated steady speed matches to ≤ 1.6e-14 relative at 60 and 240 Hz, because the implicit row's fixed point is exact.
- This becomes gate S86-2 with a 1e-6 tolerance, since transient decay sets the floor.

## P4 — Natural frequency with the valve closed (c = 0)
Analytic: f = √(β(A_A²/V_A + A_B²/V_B)/m)/2π.

| case | analytic | θ = 1 at 240 / 960 Hz | θ = 0.5 at 60 / 240 / 960 Hz |
|---|---|---|---|
| β 1.2e9, m 2 t | 23.863 Hz | −11.0 % / −0.80 % | −28 % / −3.0 % / −0.17 % |
| β 0.3e9, m 20 t | 3.773 Hz | −0.39 % / −0.05 % | −0.61 % / −0.17 % / −0.0015 % |
| β 1.8e9, m 0.5 t | 58.453 Hz | −35.6 % / −4.6 % | −59 % / −14.6 % / −1.2 % |

- The frequency error follows (ωh)²/12 for θ = 0.5, as expected for trapezoidal, and is O(ωh) for BE.
- Stiff, light cylinders need ωh ≲ 0.4 for 1 % accuracy, for example 4 substeps at 240 Hz for a 58 Hz mode.
- At 60 Hz the 58 Hz mode is under-resolved but stays stable, which is the property a game user needs.
- **The amplitude metric in this probe is flawed.** It records the instantaneous v_end/v0, which depends on phase, so I draw no decay conclusion beyond "BE damps the 24–58 Hz modes to ~0 within 2 s". The build test must measure the peak envelope.

## Decisions for the Slice 86 spec (Cycle 342)
1. **Row discretization:** θ-method soft row with default **θ = 0.5**, configurable up to 1.0 (L-stable, dissipative) for users who prefer robustness to abrupt spool steps. OQ-S86-6: measure trapezoidal ringing on discontinuous spool steps and end-stop impacts, and whether θ = 0.55 is a better default.
2. **Cavitation:** active-set floor at p_vap (default 0 Pa absolute, configurable).
3. **Ledger:** pump, throttling, fluid storage, seal, load/mechanical work, relief loss, and `numericalLoss`. Gate at 240 Hz (θ = 0.5): |residual|/pump ≤ 1e-3.
4. **Closed-form gates:** steady speed to 1e-6 (P3), locked-valve frequency to ≤ 0.5 % when ωh ≤ 0.3 (P4), plus the Naya 2011 benchmark (Note 343) through `step()`.
5. **Joint form (OQ-S86-2, proposed):** the existing `jkDistance` joint is anchor-to-anchor with per-substep anchor refresh. The actuator row should reuse its axis and Jacobian as a new joint kind, `jkHydraulicCylinder`, carrying a reference to a `FluidPowerCircuit` entry. The row's bias and softness come from the θ-coefficients each substep: F(v) = F0 − c_eff v, converted to TGS soft-row impulse form. Pressures are recovered after the velocity solve from the row's final relative velocity. The solver details are to be read in `joints.nim` during Cycle 342.

## θ-row derivation (per substep, geometry frozen)
Δp_A = e_1 + k_1 v̄ and Δp_B = e_2 + k_2 v̄, where v̄ = θ v⁺ + (1 − θ) v:
- e_1 = a_1 q_1 / (1 − θ a_1 g_1), k_1 = −a_1 A_A / (1 − θ a_1 g_1)
- e_2 = a_2 q_2 / (1 − θ a_2 g_2), k_2 = a_2 A_B / (1 − θ a_2 g_2)
- a_i = hβ/V_i and g_i = ∂q_i/∂p_i ≤ 0

With K = A_A k_1 − A_B k_2:

v⁺ (m − hθ²K + hθc) = m v + h F_n + hθ(A_A e_1 − A_B e_2) + hθ(1 − θ) K v + hθ c v.

## Cartograph
I searched again and found no fluid-power widget. The extraction candidate is still `universal-fluid-power-nim`: orifice law, β model, θ-row coefficients and an active-set floor, all as scalars with no engine types. It would be tested against P2–P4 as pure functions.
