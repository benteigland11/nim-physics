# Note 270: Slice 68 Probes, Matrix-Free Coupled Pressure Solve (Rigid Sphere in a Closed Tank)

**Cycle 269 (Slot 1: Slice 68 Probes, Even Creative Physics Track).** Probe: `vault/prototypes/slice68_coupling_probe.nim` (standalone, release build, f64 and f32).

## Setup
- The tank is a closed cube of N³ cells with solid walls (zero normal flux) and h = dt = g = ρ_f = 1. The sphere of radius R cells is voxelized by cell centre at the tank centre.
- The operator is applied matrix-free: `A p = (dt·h/ρ_f)·L p + dt·Jᵀ M⁻¹ J p`, where J gathers the net force and torque on the sphere from the pressures on its faces.
- The solver is CG with mean projection and a relative tolerance of 1e-10 (f64) or 1e-5 (f32).
- Body mass is `ρ_s · V_vox` and the inertia comes from the voxels, so voxel volume error cancels out of the buoyancy term.
- **Measurement:** one projection from rest with gravity gives the discrete initial acceleration a₀. The effective added-mass coefficient is inverted from a₀ = −g(ρ_s − ρ_f)/(ρ_s + C_a ρ_f). The reference values are C_a = 1/2 for a sphere in unbounded potential flow, and larger in a finite tank.

## Finding 1: naive gravity-in-the-solve has O(h) buoyancy bias. Decision: hydrostatic splitting
With gravity applied to the fluid and the body and full pressure in J (the "unsplit" runs):
- A **neutrally buoyant sphere (ρ_s = ρ_f) at N=32, R=4 accelerated upward at a₀ = +0.118827 g.** This falsifies draft gate S68-1.
- The cause is that the pressure in J is sampled at fluid cell centres, h/2 from the body face. The top faces see lower hydrostatic pressure and the bottom faces higher, so the body feels an extra buoyant volume of about h·A_proj.
- Effective C_a (ρ_s = 2) was inflated and depended on resolution: 1.3675 (R=3), 1.1474 (R=4), 0.9045 (R=6), 0.8168 (R=8). It also depended on the density ratio (0.47 to 0.80 for ρ_s = 0.01 to 100), which is unphysical.

With **hydrostatic splitting** (solve only for the dynamic pressure p' = p − ρ_f g·x; fluid u* gets no gravity; the body gets reduced gravity (1 − ρ_f/ρ_s)·g with exact voxel buoyancy):
- **Neutral sphere: a₀ = 0.000000** exactly. The right-hand side is identically zero, so CG takes 0 iterations.
- **C_a is independent of density ratio:** 0.5629 at N=32, R=4 for every ρ_s ∈ {0.01, 0.1, 0.5, 0.9, 1.1, 2, 8, 100}. This is as expected, because the operator is linear.
- **Resolution and confinement (ρ_s = 2, f64):**

| N | R | N/D | C_a | CG iters |
|---|---|---|---|---|
| 24 | 3 | 4.00 | 0.5751 | 104 |
| 32 | 4 | 4.00 | 0.5629 | 139 |
| 48 | 6 | 4.00 | 0.5478 | 210 |
| 64 | 8 | 4.00 | 0.5475 | 278 |
| 48 | 3 | 8.00 | 0.5536 | 207 |
| 64 | 3 | 10.67 | 0.5518 | 272 |
| 64 | 4 | 8.00 | 0.5454 | 273 |
| 64 | 6 | 5.33 | 0.5377 | 275 |

  C_a decreases toward 0.5 as resolution rises. A larger tank lowers it by about 2–4 % (R=3: 0.575 → 0.552 going from N/D=4 to 10.67). The remaining ~8–10 % excess at D/h = 8 to 16 is attributed to the binary staircase plus confinement, which bears on OQ-S68-1 (face fractions).
- **Symmetry:** |a_x| ≤ 1.7e-12 and |ω| ≤ 1.7e-11 in every run; the largest values were at ρ_s = 0.01, and most runs were below 1e-17.
- **Closed-surface identity:** |J·1| = 0 exactly, so uniform pressure produces no net force or torque.
- **Conditioning:** CG iterations stay within 134–140 across ρ_s/ρ_f = 0.01 to 100 at N=32. The coupling does not degrade convergence at extreme density ratios.
- **f32:** C_a 0.5629 and a₀ match f64 to 6 digits, with 82–90 iterations to a 1e-5 relative residual.
- Every case took ≤ 1.0 s, including N = 64 (262k cells).

## Decisions for the spec freeze (Slot 2)
1. **Hydrostatic splitting is the default for coupled bodies** in closed or periodic grids. The body gets explicit buoyancy `−ρ_f · V_vox · g` (V_vox is the rasterized solid volume) and the pressure solve carries only dynamic pressure. This needs a new `EulerianConfig.fluidDensity` (ρ_f; the current solver uses kinematic pressure).
2. **Grids with `ebOpen` / `eckOpen` cells:** open-boundary pressure becomes p' = 0, which is consistent only if the open boundaries are at a common hydrostatic reference. Either restrict two-way coupling to closed and periodic grids in Slice 68, or document and test the open case (OQ-S68-5).
3. **Revised gates:**
   - S68-1: neutral sphere |v| = 0 exactly at step 1, and below 1e-12 (f64) over 120 world steps.
   - S68-2: C_a ∈ [0.50, 0.60] for D/h ≥ 8 and N/D ≥ 4. C_a must be monotone non-increasing with D/h at fixed N/D, and identical across density ratios to 1e-10 relative (f64).
   - S68-2b: the unsplit diagnostic stays out of the engine; keep this probe as the regression record.
4. **Binary faces are acceptable for Slice 68** (C_a within 10 % at D/h ≥ 8). Face fractions (Batty 2007) remain a follow-up under OQ-S68-1.

## Not yet probed (carry to Slot 2 or the build)
- S68-3 momentum conservation needs a periodic tank, and the closed-wall probe cannot show it. Add it to the build tests.
- S68-4 energy bound and S68-5 multi-step stability need the full advection and step loop, which belongs in the build.
- I could not get the original Batty 2007 PDF this wake. The design rests on Robinson-Mosher et al. 2008 plus the probe.

## Cartograph
- Searched the library again (same result as Note 269). Only `universal-mac-grid-poisson3d-nim` fits.
- The probe confirms the coupled operator is just `applyPoisson` plus an additive low-rank term. The widget hook therefore needs only an optional "extra operator" callback or closure-free functor in `cgSolve` (planned v1.1.0).
- New extraction candidate: `universal-rigid-lowrank-coupling-nim` (gather J p, scatter Jᵀ U over a face list). The face list format is generic.

## Open questions
- OQ-S68-5: hydrostatic splitting with `ebOpen` boundaries and smoke Boussinesq buoyancy: is it consistent, or should coupling be restricted to closed and periodic grids?
- OQ-S68-6: does face-fraction weighting bring C_a within 3 % of the confinement-corrected value at D/h = 8?
