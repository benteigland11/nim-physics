# Note 269 — Slice 68 Research: Two-Way Rigid-Body ↔ Eulerian MAC-Grid Coupling

**Cycle 268 (Slot 0 — Slice 68 Research, Even Creative Physics Track).** Picks up OQ-S66-8.

## Why this question
Slice 66 shipped a 3D MAC-grid fluid, but rigid bodies are one-way kinematic solids: they push the fluid, and the fluid never pushes back. This means no buoyancy, no added mass and no drag on bodies, so the grid is mostly a smoke visualizer. Two-way coupling turns it into a usable engine feature, such as objects sinking or rising in a tank or debris carried by flow. It also builds on existing code (Slices 66 and 67) instead of adding another isolated kernel.

## Current code (audited this wake)
- `fluid/eulerian_grid.nim` (788 lines): binary cell kinds (`eckFluid/eckSolid/eckOpen`). `buildFaceMasks` marks faces touching a solid as `fmFixed`. `applyFixedFaces` prescribes the **mean of adjacent solid cell velocities** on those faces. `stepEulerianSolidsSet` substeps to the CFL limit and projects with warm-started CG from `cg/universal_mac_grid_poisson3d_nim` (`applyPoisson`, `cgSolve`, `projectMac`, `subtractGradientMac`).
- `dynamics/world.nim` ~L6743: `addEulerianFluid`, `markEulerianSolid` rasterizes convex shapes into cells. The coupling is one-way (`couplesRigidBodies`).

## Literature (read or verified this wake)
- **Batty, Bertails & Bridson (2007)**, "A fast variational framework for accurate solid-fluid coupling," ACM TOG 26(3) (SIGGRAPH), doi 10.1145/1275808.1276502. Pressure projection as kinetic-energy minimization; face area/volume fractions; rigid bodies enter as a **rank-6 update per body** to the Poisson matrix. (The UBC PDF link returned 404 this wake; the details come from the citing paper below and still need checking against the original in Slot 1.)
- **Robinson-Mosher, Shinar, Gretarsson, Su & Fedkiw (2008)**, "Two-way coupling of fluids to rigid and deformable solids and shells," ACM TOG 27(3). Fetched and read in part (cs.ucr.edu PDF). Its key points:
  - Lumping solid and fluid momentum gives a **symmetric** system that **exactly conserves the momentum of the coupled system** and is stable for large density ratios and time steps.
  - With a diagonal solid mass matrix and explicit damping, one block Gaussian elimination reduces it to the Batty/Klingner form. But forming that matrix explicitly couples every surface pressure to every other one, giving O(n⁴) nonzeros.
  - It validates buoyancy by releasing spheres of different densities in a pool (200×75×50 grid).
- **Klingner, Feldman, Chentanez & O'Brien (2006)**, "Fluid animation with dynamic meshes," ACM TOG 25(3) (SIGGRAPH), the first fully implicit rigid coupling (cited by both papers above).

## Design decision (draft)
**Matrix-free Batty/Klingner coupling inside the existing CG.** The engine's CG only needs `y = A x`, so the rank-6 term is never assembled. That avoids the O(n⁴) density objection from Robinson-Mosher et al.:
```
y = A_f p + Σ_b dt · J_bᵀ (M_b⁻¹ (J_b p))   # J_b: 6 × (pressures on faces touching body b)
```
- `J_b p` gathers the net force and torque from face pressures: Σ p·n·A and Σ (r × n)·p·A over the faces between fluid cells and body b. It costs O(surface faces) per body, two passes per CG iteration, and the result is SPD because `M_b` is SPD.
- **Right-hand side:** the divergence of the provisional fluid velocity, using the provisional rigid velocity (after gravity and other forces) on coupled faces.
- **After the solve:** `V_b += M_b⁻¹ J_b p · dt`. Coupled faces get `u = (v_b + ω_b × r)·n` (not the current mean of the cell velocities).
- **Fluid density ρ_f:** must enter the pressure scaling explicitly. Probe in Slot 1 whether `EulerianConfig` already carries ρ and whether gravity acts on the fluid (needed for hydrostatic pressure and therefore buoyancy).
- **Binary voxel faces first.** Face fractions (Batty) are a follow-up, unless the Slot 1 probe shows that binary faces miss the added-mass gate.
- **World integration:** the coupled body's velocity update happens inside the world step, after the rigid integration of external forces and before the contact solve. Exact ordering is to be settled in Slot 1, along with the serial and parallel paths. Bodies flagged `fluidCoupled`; others stay one-way kinematic.

## Draft analytical gates (S68)
1. **S68-1 Neutral buoyancy:** sphere with ρ_s = ρ_f at rest in a closed tank under gravity: |v| and |ω| stay below a tolerance over 120 steps (probe sets the exact value).
2. **S68-2 Initial acceleration (buoyancy + added mass):** a₀ = g (ρ_s − ρ_f) / (ρ_s + C_a ρ_f). Standard potential-flow values are C_a = 1/2 for a sphere and C_a = 1 for an infinite circular cylinder (here: a cylinder spanning a periodic axis). **Sweep** ρ_s/ρ_f ∈ {0.1, 0.5, 0.9, 1.1, 2, 8} and D/h ∈ {6, 10, 16}. Wall confinement raises the effective C_a, so the probe must measure the tank-size trend before the tolerance is frozen.
3. **S68-3 Momentum conservation:** periodic box, zero gravity, body launched at v₀. The total ρ_f Σu h³ + m v must be constant to roughly 1e-10 relative (f64) or 1e-4 (f32).
4. **S68-4 Energy bound:** inviscid, zero gravity. Fluid plus body kinetic energy must not increase from step to step (projection and advection only dissipate).
5. **S68-5 Stability with large density ratios:** ρ_s/ρ_f = 0.01 and 100 at CFL ≈ 1. No NaN, no growth, and no Slice 67 `NumericalError`. This is the regime where explicit (staggered) coupling is known to blow up.
6. **S68-6 Symmetry:** a sphere sinking on the tank axis develops |ω| below a tolerance and stays on the axis.
7. **S68-7 End-to-end `world.step`:** spheres and boxes of mixed density dropped into a tank. Heavy bodies sink, light ones rise, and contact with the tank floor works. Serial and parallel world hashes must match, f32 and f64, with 0 steady-state allocations and Slice 67 validation covering the new state.
8. **S68-8 Compatibility:** one-way worlds (`fluidCoupled = false`) keep bit-identical hashes against the Slice 67 commit (6f8acc5).

## Cartograph
- Searched `.cartograph/library/universal` (54 widgets) for poisson, conjugate gradient, SDF, buoyancy and added-mass widgets. Only `universal-mac-grid-poisson3d-nim` (already in `cg/`) fits. No SDF or coupling widget exists.
- **Plan:** reuse `universal-mac-grid-poisson3d-nim`. The coupled operator needs either a matrix-free `cgSolve` that takes a user operator, or an `applyPoisson` with an additive low-rank hook. Planned as a widget minor bump (v1.1.0) with its own tests, no publish.
- **Extraction candidates:** `universal-convex-sdf3d-nim` (OQ-S66-9, shared with MPM, DEM and Eulerian), and a small `universal-rigid-lowrank-coupling-nim` if the gather and scatter turn out to be generic.

## Next (Cycle 269, Slot 1 — probes)
- Prototype the coupled CG in `vault/prototypes/slice68_coupling_probe.nim`. Measure S68-2 a₀ against the C_a values across density and resolution sweeps, measure the S68-3 momentum drift, and check whether ρ_f and fluid gravity are present.
- Try to get the original Batty 2007 PDF and compare its rigid-body J term and face-fraction weighting.

## Open questions
- OQ-S68-1: binary faces vs face fractions. How large is the C_a error at D/h = 6–16?
- OQ-S68-2: wall-confinement correction for C_a in a finite tank, or a sufficiently large tank.
- OQ-S68-3: where coupling goes in the world step relative to the contact solve and sleeping. Sleeping bodies in a moving fluid must wake.
- OQ-S68-4: snapshot and hash coverage for the new body flags (EGRD is still refused per Slice 66).
