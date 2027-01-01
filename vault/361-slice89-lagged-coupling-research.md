# 361 — Slice 89 research (Cycle 352, Slot 0, Odd Hardening Track): lagged flex–host coupling instability (OQ-S88-10)

Date: 2027-01-01, 17:39 ET wake. Build Slice 89 is odd, so it is on the Hardening track.

## Question selected
OQ-S88-10 (Note 360): Slice 88's flexible beams exchange reactions with their host one substep late. A compact host (I/m = 10 m²) showed more than 1% energy growth from mass ratio 1 with **no coupling warning**. Ratio 3 reached E/E0 = 10.18. Silent energy creation in a shipped default is a correctness bug, so it takes priority over the other hardening candidates: OQ-S87-8/OQ-S85-3 (suite time budget) and OQ-S88-11 (f32 motor-impulse accuracy).

Publisher status at wake start: stage `pushed`, remote main 1f49118, 41 local commits unpushed, last_nightly_push 2027-01-01T02:20 ET (about 15 h old, under the 26 h trigger), no live test run. Nothing to recover.

## How the current coupling works (read from src/nim_physics/dynamics/world_flex.nim)
- `fxAdvanceOne` runs after the rigid solve. It feeds the host's **actual** substep acceleration (v1 − v0)/h and α into the modal Newmark solve, so the modes are already implicit with respect to the host.
- The modes' reaction (a momentum-balance impulse) is stored in `pendingForce/pendingTorque` and applied to the host at the **start of the next substep** (`beginFlexSubstep`). The host itself is explicit with respect to the modes. This is a loosely coupled (staggered) scheme.
- `flexCouplingWarning` uses a heuristic: translational mass ratio > 3, or ratio > 1 combined with a velocity-kick test. It ignores rotational inertia, which explains why the compact host never triggered it.

## Analysis: an exact coupling number
With unit-modal-mass modes, participation vector b_i = [∫φ_i dm ; ∫ r×φ_i dm] (6-vector, host frame, about the host origin; torsion included), and host mass M (6×6, which already includes the undeformed beam's rigid mass and inertia), the frozen-velocity linear equations are

    M a + Σ_i b_i q̈_i = F,        b_iᵀ a + q̈_i + ω_i² q_i = f_i.

Newmark (β = 1/4) gives q̈_i = d_i (r_i − b_iᵀ a) with d_i = 1/(1 + β h² ω_i²) and r_i the predictor residual. Substituting:

    (M − A_d) a = F − Σ_i d_i b_i r_i,    A_d = Σ_i d_i b_i b_iᵀ.

The lagged scheme solves M aⁿ = F − Σ d_i b_i r_i + A_d aⁿ⁻¹, a fixed-point iteration in time with iteration matrix G = M⁻¹A_d. **Coupling number κ = ρ(M⁻¹A_d)**, computed as the largest eigenvalue of M^{-1/2} A_d M^{-1/2}. Because the full FFR mass matrix [[M, B],[Bᵀ, I]] is SPD, M − A_1 is its Schur complement, so κ < 1 always. The lag is not an immediate divergence: it is a one-substep delay with gain κ, which injects energy into the coupled oscillation. This is the same mechanism as the added-mass instability of loosely coupled FSI (Causin, Gerbeau & Nobile 2005). The condensed form (M − A_d) is the standard cure: the added-mass partitioned (AMP) idea of Banks, Henshaw, Schwendeman et al., applied here with a negative, exactly known added mass.

## Probe (vault/prototypes/slice89_coupling_number_probe.nim), run this wake
Built with the Slice 88 test helpers (`makePair`, two opposing Kane beams, 8 elements, 4 modes, 60 Hz × 4 substeps, h = 1/240 s). b_i comes from `flexMomentum` evaluated with q = 0, q̇ = e_i, ω = 0. E/E0 is the maximum over the run (20 s for I/m 150, 5 s for I/m 10, spin 2 rad/s about z), f64. The E/E0 values reproduce Note 360 exactly (1.000239, 1.015581, 7.850162, 1.051290).

| I/m (m²) | ratio | κ_d | κ_1 (d=1) | max E/E0 |
|---|---|---|---|---|
| 150 | 0.01 | 0.00793 | 0.00793 | 1.000002 |
| 150 | 0.1 | 0.07281 | 0.07285 | 1.000017 |
| 150 | 0.3 | 0.18482 | 0.18493 | 1.000054 |
| 150 | 1 | 0.40044 | 0.40069 | 1.000239 |
| 150 | 2 | 0.53392 | 0.53425 | 1.000770 |
| 150 | 3 | 0.60066 | 0.60103 | 1.002017 |
| 150 | 4 | 0.64070 | 0.64110 | 1.005297 |
| 150 | 5 | 0.66740 | 0.66781 | 1.015581 |
| 150 | 10 | 0.72807 | 0.72852 | 7.850162 |
| 10 | 0.01 | 0.03211 | 0.03211 | 1.000025 |
| 10 | 0.1 | 0.24882 | 0.24885 | 1.000282 |
| 10 | 0.3 | 0.49764 | 0.49770 | 1.001119 |
| 10 | 1 | 0.76559 | 0.76569 | 1.051290 |
| 10 | 2 | 0.86545 | 0.86556 | 16.496096 |
| 10 | 3 | 0.90479 | 0.90490 | 52.573955 |
| 10 | 4 | 0.92583 | 0.92594 | 76.898797 |
| 10 | 5 | 0.93893 | 0.93905 | 97.014254 |
| 10 | 10 | 0.96628 | 0.96640 | 4.5e17 |

Findings:
1. κ explains the rotational-inertia dependence that the mass ratio misses. Compact-host ratio 1 has κ = 0.766, above the I/m-150 ratio-5 case (0.667).
2. κ alone is **not a sharp threshold**. The 1% line falls between κ 0.601 and 0.667 for I/m 150 (20 s), and between 0.498 and 0.766 for I/m 10 (5 s). Growth also depends on run length and spin. Every case with κ ≤ 0.5 stayed below 0.12% growth; every case with κ ≥ 0.667 exceeded 1%.
3. d_i ≈ 1 for these soft modes: κ_d and κ_1 differ in the fourth digit. Stiff modes would reduce κ through d_i.
4. Conclusion: a better warning is worth having (κ > 0.5), but the real fix must remove the lag, not just report it.

## Candidate fixes
- **A. Condensed host velocity update (recommended).** Each substep, before the rigid solve, compute A_d and the predicted modal reaction −Σ d_i b_i r_i from the beam state at the start of the substep. Apply the host's external and predicted reaction velocity update with (M − A_d)⁻¹ (6×6 SPD Cholesky) instead of M⁻¹. After the solve, the modes advance with the actual host acceleration as now. The reaction actually delivered is then booked against the prediction. For a free host this is the exact linear coupled solution; the lag survives only in velocity-dependent (gyroscopic/centrifugal) terms and in constraint impulses that the solver computes against the rigid M. **Precedent in this engine:** the marine path already performs an implicit 6×6 added-mass velocity update outside the constraint solver (`world.nim` ≈ l. 6004–6014, `solveAddedMass6x6Cholesky` from Cartograph widget universal-marine-hydro3d-nim). Here the added mass is negative (−A_d), and M − A_d stays SPD by the Schur argument.
- **B. Per-body 6×6 generalized inverse mass in the constraint solver.** This is exact for jointed hosts too, but touches solver.nim and solver_simd.nim (8 and 2 uses of invInertiaWorld), the hot path for every body. Too broad for one hardening slice; keep it as a follow-up if A fails the jointed-host gates.
- **C. Sub-iterated staggered coupling with Aitken Δ² relaxation** (Küttler & Wall 2008). Each iteration repeats the host solve, and convergence slows as κ → 1 (Causin et al. 2005 show the same effect in strongly coupled schemes). Rejected on cost and determinism grounds.

## Cartograph search (this wake)
- `.cartograph/library/` holds 81 entries (universal, modeling, modeling-sendcutsend-dfm-python); the departments folder is linked. A grep of widget.json files for aitken, added mass, partitioned, Schur, Woodbury, eigen and power iteration found:
  - **universal-marine-hydro3d-nim**: `AddedMass6`, `solveAddedMass6x6Cholesky` (6×6 SPD Cholesky for (M + A)x = b). **Reuse for fix A**; pass M − A_d as the matrix. It is already imported through `fields/marine.nim`.
  - **universal-sym-eigen-nim** (`cyclicJacobi`): reuse for an exact κ eigenvalue in the warning. 6×6 Jacobi replaces the probe's power iteration.
  - universal-fluid-coupling3d-nim 1.22.0 (generalized inverse-mass evaluator for soft coupling) is related but SPH-specific; no fit.
- No partitioned-coupling or Aitken widget exists. A small `universal-condensed-coupling6-nim` widget (κ and condensed update from b_i, d_i, M) is a possible extraction in the build wake, once fix A is verified.

## Draft Slice 89 gates (to be frozen in Notes 362–363)
1. Compact-host sweep (I/m 10, 5 s and 20 s) and I/m 150 sweep (20 s), ratios 0.01–100: max E/E0 ≤ 1.01 through ratio 100 in f64 and f32, or a documented physical limit. Today ratio 1 on the compact host fails.
2. Free-host momentum: angular-momentum drift and ledger residual no worse than Slice 88 (1.4e-14 / 1.5e-14 f64).
3. Kane spin-up and static sag unchanged within existing tolerances; kinematic and static hosts bit-identical to Slice 88. Condensation applies only to dynamic hosts.
4. κ-based `flexCouplingNumber` query and warning with threshold 0.5; after fix A, the warning should fire only where the remaining lag still matters (jointed hosts, TBD).
5. Jointed host: revolute-hub case (wind-turbine style) with a light hub and heavy blades. This is the case where fix A may not be enough (see OQ-S89-2).
6. Viability scene (proposal): a satellite with two large flexible solar arrays and a light bus (high κ), doing a reaction-wheel slew with an attitude controller for ≥ 120 s. Measure total angular momentum, pointing settle, array tip deflection vs a modal estimate, and energy against controller work. Rerun the 180 s turbine for regressions. Serial, 4, and 8 workers plus restore must give identical hashes.
7. Zero allocations per step; step-time overhead ≤ 1.15× Slice 88 on flex scenes.

## Sources
- P. Causin, J.F. Gerbeau, F. Nobile, "Added-mass effect in the design of partitioned algorithms for fluid–structure problems", Comput. Methods Appl. Mech. Engrg. 194 (42–44), 4506–4527, 2005 (abstract read this wake, sciencedirect S0045782504005328).
- "A stable partitioned FSI algorithm for rigid bodies and incompressible flow. Part II: General formulation", J. Comput. Phys., 15 Aug 2017, pp. 469–500 (abstract read, sciencedirect S0021999117303431); Part I: arXiv:1308.5913 (Banks, Henshaw, Schwendeman). These give the AMP idea of putting the added-mass tensor into the rigid-body equations.
- U. Küttler, W.A. Wall, "Fixed-point fluid–structure interaction solvers with dynamic relaxation", Comput. Mech. 43, 2008. Cited from a search result only; the paper was not read this wake.
- Project Chrono `ChModalAssembly` reference (api.projectchrono.org 9.0.0): modal bodies are assembled monolithically with the multibody system (Herting / Craig–Bampton, after Sonneville et al. 2021).

## New open questions
- OQ-S89-1: does fix A fully remove growth for free hosts once the velocity-dependent terms stay lagged? Prototype next wake by applying A inside the probe's world through a patched copy of world_flex.
- OQ-S89-2: for jointed hosts, the constraint solver still sees M. Does fix A suffice for a light revolute hub carrying heavy blades, or is fix B needed?
- OQ-S89-3: should A_d be updated every substep (it depends only on b_i, which is constant in the host frame, and on h) or cached with the host's world rotation? It is constant in host coordinates, so rotate M into host coordinates once per substep.
