# Note 310 — Cycle 309 (Slot 1): Slice 78 probes — energy ledger sampling and conduction solver (Even Creative Track)

Probe: `vault/prototypes/cycle309_thermal_probe.nim`; output: `cycle309_thermal_probe.out`. Built with `-d:release`, run end-to-end through the real `w.step`. E_mech = ½mv² + ½Iω² + m g y, with g taken from `w.cfg.gravity`. A lone, light probe; no full-suite run beside it.

## P1 — sliding brake (box 0.5 m, m = 2 kg, on a static floor)
| case | ΔE_mech measured | ½mv0² | μmgd (Coulomb estimate) | ΔE vs ½mv0² |
|---|---|---|---|---|
| f64 v0=3, μ=0.4, dt=1/60 | 8.999998 | 9.0 | 9.563376 | −2.14e-7 |
| f32 same | 8.999998 | 9.0 | 9.563357 | −2.38e-7 |
| f64 v0=0.05, dt=1/60 | 2.498574e-3 | 2.5e-3 | 1.512814e-3 | −5.70e-4 |
| f64 v0=3, dt=1/240 | 9.000065 | 9.0 | 9.600172 | +7.17e-6 |
| f32 v0=3, dt=1/240 | 9.000116 | 9.0 | 9.600212 | +1.29e-5 |
| f64 v0=0.05, dt=1/240 | 2.541617e-3 | 2.5e-3 | 2.298383e-3 | +1.67e-2 |
**Finding:** the measured mechanical-energy drop matches ½mv0² closely. The Coulomb estimate μmgd is off by 6–7 % at v0 = 3 and by 40 % at v0 = 0.05, because the discrete stop distance differs from the continuous value. **So heat must come from the measured energy the solver removes, not from an analytical friction formula.** The low-speed 1/240 case's +1.7 % comes from the settling phase, before the push. The spec's brake gate must measure from a fully settled state and use a relative bound that scales with v0. The v0 = 30 m/s, μ = 0.8 cases slid off the 50 m half-width floor (stop distance about 57 m), so those rows are a probe-setup artifact and were dropped. The build must use a larger floor.

## P2 — bouncing sphere (r = 0.1 m, m = 1 kg, dropped from 1 m)
- The velocity ratio v_out/v_in equals e exactly (0.5000 and 0.9000 printed to 4 decimals). e = 0 gives no rebound, as expected.
- The impact step's energy loss is 1.02–1.47× the impulse-only value (1−e²)·KE_pre, and the gap closes with dt: e = 0.5 gives 1.0626 at dt = 1/60 and 1.0179 at 1/240. The extra loss is real numerical dissipation in the impact step (speculative contact and gravity within the step). **For the ledger to close it must go to heat as well**, so the impulse-only formula cannot be the heat source either.

## OQ-S78-1 decision (probe-backed)
Use the **island energy ledger**: Q_diss(island) = E_mech,pre − E_mech,post − W_ext. W_ext is the work of applied forces, motors, tendons and other non-contact sources during the step; gravity is already inside E_mech. Split Q_diss among the island's touching pairs in proportion to Σ_substeps |λ·v_rel| (normal plus tangential), then between the two bodies of each pair by effusivity. A pair with zero weight gets nothing. Negative Q_diss (energy gain from position correction or restitution overshoot) is never booked as cooling. It goes into `thermalLedger.numericalGain` and is reported, so the ledger closes exactly and stays honest. Gates check closure to round-off and the brake against ½mv0² within measured bounds (about 1e-6 f64 and 2e-5 f32 at v0 = 3 from rest).
Open: islands with joints or motors need W_ext accounting before they can join. The first slice could limit dissipation heating to contact-only islands and report the others as unaccounted. Decide at the spec freeze.

## P3 — implicit conduction (backward Euler, (C/dt + L)T¹ = (C/dt)T⁰) on a chain
| N | G·dt/C | Jacobi iters | CG iters | heat-sum rel. error |
|---|---|---|---|---|
| 10 | 9.2e-4 | 3 | 3 | 1.6e-16 |
| 10 / 100 / 1000 | 9.2e-2 | 11 | 9 | 0 |
| 100 | 133 | 6356 | 99 | −2.5e-14 |
Copper 1 cm spheres (C ≈ 1.445 J/K, G = 2ak ≈ 0.08 W/K for a ≈ 1e-4 m) are mild and both methods converge in a few iterations. Very small or very conductive bodies make the system stiff; Jacobi then needs about 64× as many iterations as CG. **OQ-S78-4 decision:** Jacobi-preconditioned CG per island (the matrix is SPD), ordered reductions for determinism. Heat is conserved to round-off either way.

## Cartograph
Re-checked: there is still no thermal widget. Reuse is unchanged: `universal-hertz-mindlin-contact-nim` (contact radius) and `universal-view-factor3d-nim`. A CG widget may already exist inside `universal-mac-grid-poisson3d-nim`; it is grid-specific, so a small graph-CG would live in the new `universal-thermal-network-nim` candidate. The spec freeze checks for a generic CG/sparse widget first.
