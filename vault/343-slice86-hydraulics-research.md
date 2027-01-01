# Note 343 — Cycle 340 (Slot 0): Slice 86 research — fluid-power hydraulic actuators (Even Creative Track)

**Question.** Slice 84/85 gave the engine tracked excavators that drive and turn, but their working equipment (boom, arm, bucket) has no actuation model. Can hydraulic cylinders (chamber pressure dynamics, a proportional spool valve, pump and tank, later relief valves and accumulators) be coupled to the TGS rigid-body solver stably at game and real-time rates (60–240 Hz with the usual substeps) and accurately, without the 1e-6–1e-4 s steps the literature says explicit hydraulics need?

## Sources
- Naya, Cuadrado, Dopico, Lugrís (2011), "An efficient unified method for the combined simulation of multibody and hydraulic dynamics: comparison with simplified and co-integration approaches", *Archive of Mechanical Engineering* 58(2), doi 10.2478/v10180-011-0016-4 (PDF: journals.pan.pl/Content/84482/PDF/07_paper.pdf).
  - Chamber continuity: ṗ_i = β_i/V_i (−V̇_i + ΣQ).
  - Orifice: Q = C_d A_or sqrt(2|Δp|/ρ) sign(Δp).
  - β(p) = (1 + a p + b p²)/(a + 2 b p), but a and b are not given in the text.
  - The paper says hydraulics is stiff (β up to 700 MPa), so explicit solvers need steps of 1e-6–1e-4 s. Its monolithic index-3 augmented Lagrangian runs at 10 ms, but only with a penalty of 1e10.
  - **Its benchmark is fully specified, so we reuse it below:** rod L = 1 m, m = 200 kg, tip mass M = 250 kg, pinned at A(0,0); cylinder from the rod midpoint to B(√3/2, 0); A = 0.0065 m², cylinder length 0.442 m, viscous c = 1e5 N s/m; C_d = 0.67, ρ = 850 kg/m³, p_P = 7.6 MPa, p_T = 0.1 MPa; A_i = 0.0005κ, A_o = 0.0005(1−κ); starts at rest at 30° in equilibrium; κ = κ0 up to 2 s, κ0 − 0.01 from 2 to 6 s, κ0 + 0.01 from 6 to 10 s.
- Algoryx AGX Dynamics user manual, ch. 20 "AGX Hydraulics" (algoryx.se). Hydraulics there is a 1D flow graph built on the PowerLine drivetrain framework. A FlowConnector is a constraint that keeps junction flow summing to about zero, and its **compliance (volume per pressure) is the fluid, hose and junction compressibility**. Pressure is therefore the constraint multiplier. Actuators are tied to a prismatic or hinge constraint. This supports a constraint-based formulation.
- Rahikainen, Kiani, Sopanen, Jalali, Mikkola (2018), "Computationally efficient approach for simulation of multibody and hydraulic dynamics", *Mech. Mach. Theory*; and "Combined semi-recursive formulation and lumped fluid method for monolithic simulation of multibody and hydraulic dynamics", *Multibody Syst. Dyn.* (2018), doi 10.1007/s11044-018-9631-x. These establish lumped-fluid monolithic coupling as the standard. I read only the abstracts and listings, not the full text.
- Borutzky, Barnard, Thoma (2002), "An orifice flow model for laminar and turbulent conditions", *Simul. Model. Pract. Theory* 10(3–4):141–152, doi 10.1016/S1569-190X(02)00092-8. The sqrt law has an infinite slope at Δp = 0, which breaks solvers, so a laminar (linear) regime at small Δp is physically justified. I read only the abstract. The probe uses a simpler smooth stand-in: q ∝ Δp/(Δp² + p_lam²)^{1/4}.
- Cartograph: I searched `.cartograph/library/*/*/widget.json` for hydraulic, orifice, valve, fluid power and actuator and found **no matching widget**. The only department is woodworking, which is unrelated. Reuse candidates for the build: `universal-drivetrain-nim` (a pump shaft driven by the Slice 82 engine or drivetrain) and `universal-track-terramechanics-nim` (the excavator base). Candidate extraction: `universal-fluid-power-nim`, holding the orifice law, β model, chamber update and soft-row coefficients as pure scalar code with no engine types.

## Probe (measured) — `vault/prototypes/cycle340_hydraulic_cylinder_probe.nim`
This is the Naya benchmark reduced to one coordinate θ, with constant β as a probe assumption (1.2e9 Pa, and 1.8e9 Pa with 2e-4 m³ of hose dead volume per chamber). The reference is RK4 at h = 1e-6 s. The cavitation floor is p ≥ 0. Errors are max over 10 s sampled at 240 Hz, excluding 20 ms after each spool switch, because the pressure moves about 0.27 MPa/ms there and a one-step timing offset would otherwise dominate the metric.
- The equilibrium reproduces the paper: F = (2M + m)g = 6867 N, κ0 = 0.464608, p1 = 3.3218 MPa, p2 = 4.3782 MPa. This is consistent with the paper's Fig. 5 ranges (about 3.2–3.6 and 4–4.6 MPa). At 10 s the reference gives s = 0.570598 m.
- **Explicit** (symplectic Euler mechanics, forward-Euler pressures): it blows up at 60 Hz, and at 240 and 960 Hz it gives 86–88 mm / 19–112 MPa errors because it is caught only by the cavitation floor. It needs 3840 Hz for the Naya case (0.006 mm) and 15,360 Hz for the adversarial ±0.05 spool case (0.20 mm).
- **Linearly implicit coupled**: backward Euler in ω, p1 and p2 together, with the orifice linearized about p_n and geometry frozen over the step. This is exactly one soft velocity row on the actuator axis, F(v) = F0 − c_eff v, with
  - c_eff = c + A²(a1/(1 − a1 G1) + a2/(1 − a2 G2)), where a_i = hβ/V_i and G_i = ∂Q_i/∂p_i ≤ 0;
  - pressures recovered afterwards as p1 = b1 + d1 v and p2 = b2 − d2 v.

  Measured errors:

  | Case | 60 Hz | 240 Hz | 960 Hz | 3840 Hz |
  |---|---|---|---|---|
  | Naya | 0.147 mm / 6 kPa | 0.046 mm / 3 kPa | 0.020 mm | 0.015 mm |
  | Adversarial ±0.05 spool | 14.5 mm / 0.43 MPa | 2.2 mm / 21 kPa | 1.1 mm | 0.038 mm |

  The results are nearly identical at β = 1.8e9 with dead volume, and there is no instability at any rate.
- Anomaly: in the adversarial case the implicit error rises again to 0.25 mm at 15,360 Hz. The hunch is the cavitation floor, which is applied after the solve rather than as an inequality. This is OQ-S86-3.
- Conclusion: **treat the cylinder as a compliant, velocity-affine actuator row inside the existing TGS soft-row machinery**, refreshed each substep from the chamber state. This is AGX's "pressure is a multiplier, compliance = V/β" idea in our formulation. The alternative, explicit sub-cycling, would need about 16–64 hydraulic substeps per 240 Hz step.

## Draft scope for Slice 86 (to refine in cycles 341–342)
- `HydraulicCylinder[T]`: a prismatic joint plus piston and rod areas (asymmetric A_A ≠ A_B), stroke, dead volumes, β model (constant or pressure-dependent with air fraction), viscous and Coulomb seal friction, and end-of-stroke cushion or stops.
- `SpoolValve4_3[T]`: κ ∈ [−1, 1], P→A/B→T edges with overlap or deadband and leakage, and regularized orifices. Also a pump (fixed pressure source first; later displacement × shaft ω from the drivetrain), a tank, and a relief valve.
- Per-substep row: coefficients from the implicit solve above, the solver impulse, then a pressure update from the solved velocity. The cavitation floor becomes a one-sided clamp.
- Energy ledger: pump work = Σ p Q_pump; valve throttling loss = Σ Δp Q (always ≥ 0); fluid elastic storage = Σ V p²/(2β) under constant β; seal friction; mechanical work on the rod. The ledger residual is a gate.
- Snapshots (HYDR chunk: pressures, spool), determinism with serial = 4 workers, float32 and float64.

## Candidate gates (draft)
- S86-1: the Naya benchmark through the real `step()` API, using a 3D rod body and a prismatic cylinder on two ball joints. Compare s(t), p1(t) and p2(t) with an independent RK4 h = 1e-6 reference written in the test. Target at 240 Hz: |Δs| ≤ 0.1 mm and |Δp| ≤ 10 kPa outside 20 ms switch windows.
- S86-2: steady extension speed vs the orifice closed form, v = C_d A_or sqrt(2Δp/ρ)/A, for a given load.
- S86-3: hydraulic natural frequency vs √(βA²(1/V1 + 1/V2)/m_eff), with a locked spool.
- S86-4: energy ledger closure, with a planted leak that must be caught.
- S86-5: an adversarial sweep over β {0.2, 1.2, 1.8}e9, mass ×{0.1, 1, 10}, spool steps, near end of stroke, and 60/240/960 Hz.
- S86-6: determinism and snapshots.
- Viability scene idea: a 20 t excavator (Slice 84 crawler base) with boom, arm and bucket on three cylinders and one pump. It lifts a 2 t load, slews or dumps, and then the crane load drops suddenly to trigger the relief valve. 60–120 s, f32/f64, serial and parallel.

## Open questions
See OPEN_QUESTIONS.md, OQ-S86-1..5.
