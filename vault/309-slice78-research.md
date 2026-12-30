# Note 309 — Cycle 308 (Slot 0): Slice 78 research, Even Creative Track — thermal rigid bodies (frictional heating, contact conduction, convection and radiation)

## Track and choice
Build Slice 78 is even, so it belongs to the Creative track. Hardening work from Slice 77 (OQ-S77-11..14: new-test cost, contention hunch, unrecorded gates, paused Cartograph checkins) waits for Slice 79, the next odd slice.
The rigid-body world has no temperature state at all (`grep temperature|thermal` in `dynamics/` finds none). Temperature exists only in the Eulerian smoke grid (`fluid/eulerian_grid.nim`), the XPBD thermal tags (`soft/xpbd.nim` thermalKind) and the view-factor module (`fluid/view_factors.nim`). The question for Slice 78: **can rigid bodies carry a temperature that is heated by friction and by inelastic impacts, and exchanges heat through contacts, the air and radiation, with an exact energy ledger?** Uses: brakes and clutches, machining and sliding wear, re-entry and rocket parts (Slice 72), thermal soak in data-centre hardware scenes.

## Physics model (lumped capacitance per body)
1. **Lumped body temperature** T_i with heat capacity C_i = m_i c_p,i. Valid when the Biot number Bi = h L_c / k < 0.1, with L_c = V/A (Incropera et al., ch. 5). The API reports Bi per body and warns when Bi ≥ 0.1. It does not solve internal conduction.
2. **Dissipation becomes heat.** Each step, the energy the contact solver removes from a contact pair, through friction and inelastic normal impulses, goes into the two bodies' heat. Split it by thermal effusivity e = sqrt(k ρ c_p), following Blok's partition idea (Blok, "The flash temperature concept", Wear 1963): fraction e_A/(e_A+e_B) goes to A. A per-material override is allowed.
   - Ledger target: E_mech + E_thermal + E_lost-to-ambient stays constant to round-off **when the dissipation term is measured as the actual per-pair work**: sum of λ·(v_rel) over substeps, using the post-solve velocity. Spec freeze must decide exactly where in TGS substeps that work is sampled. Conservative impulse schemes are not exactly energy-neutral, so the gate reports the residual rather than assuming zero.
3. **Contact conduction.** For each touching pair, the heat flow is Q = (T_A − T_B)/R. R = 1/(2 a k_s) is the steady constriction resistance of a circular spot of radius a on two half-spaces, with harmonic-mean k_s = 2k_A k_B/(k_A+k_B) (Holm, *Electric Contacts*; Yovanovich's constriction papers). Radius a comes from Hertz theory via `universal-hertz-mindlin-contact-nim` for sphere-type pairs, or from the hydroelastic contact area (Slice 76) when that model is used, a = sqrt(A/π). Optional surface conductance h_c (Cooper, Mikic & Yovanovich 1969) for flat rough joints: Q = h_c A ΔT.
4. **Convection to ambient air**: Q = h A (T − T_amb). The user gives h, or it follows from a forced-convection correlation driven by body speed. Spec decision: start with a user-given h plus the sphere correlation Nu = 2 + 0.6 Re^½ Pr^⅓ (Ranz–Marshall); the correlation stays optional.
5. **Radiation**: Q = ε σ A (T⁴ − T_amb⁴) to ambient, plus optional body-to-body exchange using `universal-view-factor3d-nim` (already in the library) for closed scenes.
6. **Thermal expansion (optional, stretch):** scale collision radius by (1 + α ΔT). Deferred unless cheap; it changes mass properties and broadphase bounds.

## Integration
Heat ODE per body: C dT/dt = Q_diss + ΣQ_cond + Q_conv + Q_rad. Conduction is stiff for small, conductive bodies (time constant τ = C R). Plan: implicit (backward-Euler) conduction over the contact graph, solved per island with CG or Jacobi; this is unconditionally stable. Convection is linear, so treat it implicitly too. Radiation is nonlinear, so linearize it about T^n (4εσA T_n³). Mechanical dynamics do not depend on T unless expansion or T-dependent friction is enabled, so the thermal step can follow the mechanical step (one-way per step, deterministic).

## Analytical and invariant tests to carry into the spec
- Lumped convective cooling: T(t) = T_amb + (T0 − T_amb) e^{−t/τ}, τ = m c_p/(h A). Check f32 and f64 against the closed form.
- Two-body contact equilibrium: final T = (C_A T_A + C_B T_B)/(C_A + C_B), with exponential approach rate (1/C_A + 1/C_B)/R.
- Sliding block brake: a block slides to rest under Coulomb friction on a fixed plate. The heat gained should equal ½ m v0² (no gravity work, horizontal surface); the measured residual is reported.
- Bouncing ball with restitution e: the heat gained per bounce should equal the kinetic-energy loss (1 − e²) ½ m v².
- Radiative cooling of an isolated hot sphere, compared with the closed-form T(t) for pure T⁴ radiation into 0 K, plus a check against ambient.
- Adversarial sweep: mass ratio 1:1000, conductivity ratio 1:10⁴ (copper vs PTFE), speeds 0.01–30 m/s, dt 1/60–1/1000. Check stability (no overshoot past either temperature) and determinism (serial = stepParallel bit-identical).
- End-to-end: every case runs through `w.step` / `w.stepParallel`, not isolated kernels.

## Cartograph search (this cycle)
Library has 60 universal widgets. Relevant: `universal-hertz-mindlin-contact-nim` (contact radius a; reuse), `universal-view-factor3d-nim` (radiation exchange; reuse if body-body radiation is in scope), `universal-pressure-field-contact3d-nim` (contact area for hydroelastic pairs), `universal-contact-manifold3d-nim`. No thermal-network or lumped-heat widget exists, so a `universal-thermal-network-nim` (implicit graph heat solver, Biot check, ledger) is an extraction candidate.

## Open questions for Cycles 309–310
- OQ-S78-1: where to sample frictional work inside TGS substeps so the ledger residual is smallest; probe with the sliding block and bouncing ball.
- OQ-S78-2: should heat also go into snapshot (new chunk bit) in this slice? Probably yes, for rollback determinism.
- OQ-S78-3: T-dependent friction coefficient (fade) as an opt-in coupling. Stretch only.
- OQ-S78-4: is a Jacobi solve over the contact graph enough at copper-on-copper conductivity, or is CG needed?

## Sources
- F. P. Incropera, D. P. DeWitt, T. L. Bergman, A. S. Lavine, *Fundamentals of Heat and Mass Transfer*, 6th ed., Wiley, 2007 (lumped capacitance and Bi < 0.1, ch. 5; radiation, ch. 12–13).
- M. G. Cooper, B. B. Mikic, M. M. Yovanovich, "Thermal contact conductance", Int. J. Heat Mass Transfer 12 (1969): https://www.sciencedirect.com/science/article/abs/pii/0017931069900118
- H. Blok, "The flash temperature concept", Wear (1963): https://www.sciencedirect.com/science/article/abs/pii/0043164863902837
- R. Holm, *Electric Contacts: Theory and Application*, 4th ed., Springer, 1967 (constriction resistance of a circular spot).
- W. E. Ranz, W. R. Marshall, "Evaporation from drops", Chem. Eng. Prog. 48 (1952) (sphere convection correlation).
- Waterloo MHTL paper library (Yovanovich group, constriction and contact resistance): https://www.mhtlab.uwaterloo.ca/
