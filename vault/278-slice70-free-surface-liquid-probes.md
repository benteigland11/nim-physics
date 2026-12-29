# Note 278 — Slice 70 Probes: Free-Surface Transport, Pressure Boundaries and Floating Bodies

**Cycle 277 (Slot 1 — Slice 70 Probes, Even Creative Physics Track).** Follows Note 277. Slice 70 builds at cycle 279. All probes are standalone release builds against the installed \`cg/\` widgets; they do not run through the world \`step()\` yet. The live world integration (predictor, rasterization and \`projectCoupledCore\`) was read to reproduce its coupling equations. No \`src/\` or \`tests/\` files changed.

Probes, compiled from the repository root with \`nim c -d:release --path:. vault/prototypes/<file>.nim\`:
- \`cycle277_free_surface_lib.nim\`: multi-step 3D MAC/VOF prototype, ρ_f = 1, gravity along −z.
- \`cycle277_free_surface_probe.nim\`: transport, flat lake, standing waves, dam break, Ritter.
- \`cycle277_free_surface_body_probe.nim\`: bodies, displacement, sealed and extreme domains, walls, cost.
- \`cycle277_free_surface_extra_probe.nim\`: f32 divergence spike and pressure-impulse exchange.
- \`cycle277_logs/\`: recorded output for both precisions.

## 1. Transport (S70-1)
Periodic translation over one full period, and a divergence-free periodic vortex run forward and then reversed. L1 is normalized by the initial liquid volume. "Mixed" counts cells with 0.05 < C < 0.95; the initial count follows the slash. The sphere is 16³ with radius 0.28 (translation) or 0.18 (vortex); the disk is 32² with radius 0.18.

| Case | Donor L1 | Compressive L1 | Donor mixed | Compressive mixed |
| --- | --- | --- | --- | --- |
| Slab translation | 0.71563 | 0.00000 | 25/1 | 1/1 |
| 3D sphere translation | 1.41989 | 0.44670 | 2880/200 | 296/200 |
| 3D sphere vortex | 0.87402 | 0.20699 | 376/104 | 120/104 |
| 2D disk translation | 0.69990 | 0.04171 | 286/32 | 32/32 |
| 2D disk vortex | 0.64172 | 0.05222 | 256/32 | 32/32 |

Both schemes kept 0 ≤ C ≤ 1 exactly in these tests. Transport volume error was at most 9.2e-15 (f64) and 8.1e-8 (f32). Compressive transport wins every case and remains the default. Its 3D sphere error is still considerable, so the gate should require improvement over donor-cell transport rather than a very small absolute error. Compressive transport also redistributes receiver excess: a cumulative 39.5 cell volumes were moved during the 3D sphere translation  while conserving the total.

## 2. Hydrostatics and ghost pressure (OQ-S70-1)
Flat pools, 16 × 12 cells, 120 steps of 0.01 s.

| Ghost choice | Depth 0.25 m: bottom p/ρ | Depth 0.265625 m | Depth 0.28 m |
| --- | --- | --- | --- |
| Analytic | 2.145938 | 2.299219 | 2.440238 |
| Zero | 2.452500 | 3.065625 | 3.065625 |
| Own run / average / local / hybrid | 2.145938 | 2.299219 | 2.440238 |
| Gibou (θ ≥ 0.1) | 2.145938 | 2.513813 | 2.513813 |

The proposed hydrostatic ghost keeps the bottom pressure within 6.2e-16 relative (f64) and 1.3e-6 (f32). Maximum speeds were 2.8e-12 m/s and 1.8e-6 m/s, respectively. All hydrostatic variants kept flat lakes at rest. The tested Gibou variant is wrong when the surface cell is less than half full, because the cell centre then lies above the surface.

Lateral-face choices:
- **Own run:** as proposed in Note 277, extrapolate the liquid cell's run surface onto every liquid–air face.
- **Average:** average own and neighbouring-column surfaces when the neighbouring column contains liquid.
- **Local hybrid:** hydrostatic above the liquid, zero on lateral faces and undersides.
- **Adaptive:** hydrostatic above the liquid. On a lateral face, look down the adjacent air column by up to two cells; if its liquid surface differs from the current surface by at most 1.5 h, use the hydrostatic ghost; otherwise use zero. Undersides use zero.

Standing waves, closed tank L = 1 m, amplitude 0.01 d, 2.5 exact periods, compressive transport and semi-Lagrangian velocity advection. Exact periods: 1.8515, 1.3976 and 1.1818 s.

| Depth (m) | Adaptive frequency error, 16 columns | 32 columns f64 / f32 | 32-column amplitude after ~2 periods |
| --- | --- | --- | --- |
| 0.125 | 4.53% | 2.08% / 2.08% | 0.980 |
| 0.25 | 6.81% | 3.34% / 3.34% | 0.980 |
| 0.5 | 8.73% | 4.45% / 4.45% | 0.977 |

At 64 columns, d = 0.25 m, the error fell to 1.64% and amplitude remained 0.993.

| Alternative, 32 columns | Wave frequency error, d = 0.25 / 0.5 m | Coarse dam-break Z(2), Z(3), depth > 0.1a |
| --- | --- | --- |
| Zero | 83.48% / 13.56% | 2.389, 3.707 |
| Own run | 3.34% / 4.45% | 1.056, 1.056 (frozen) |
| Average | 3.36% / 4.45% | 1.056, 1.056 (frozen) |
| Local hybrid | 5.46% / 4.47% | 2.351, 3.507 |
| Gibou | 6.04% / 16.41% f64; 21.67% for d=0.5 f32 | 2.475, 3.722 |
| Adaptive | 3.34% / 4.45% | 2.352, 3.539 |

**Decision:** use adaptive ghost pressure. The Note 277 rule balances a flat lake and small waves, but it also balances a vertical dam face against dry air, so the dam does not collapse. The weighted Gibou method is not needed and performed worse here with the tested threshold C > 10⁻⁴.

Donor-cell wave transport with adaptive pressure gave 15.31% frequency error and grew to 3.03 times the initial amplitude. MacCormack velocity advection, tested with the local hybrid, grew a wave to 28.95 times its initial amplitude. Keep semi-Lagrangian velocity advection.

## 3. Dam break and Martin & Moyce (OQ-S70-6)
The publisher again returned 403, but an archived copy of the original paper was readable: Martin & Moyce, Phil. Trans. R. Soc. A 244 (1952), 312–324, https://web.archive.org/web/2024/https://royalsocietypublishing.org/doi/pdf/10.1098/rsta.1952.0006 .

- p. 313: initial height = n² a, Z = z/a, **T = n t (g/a)^(1/2)**. τ = t (g/a)^(1/2) is a separate symbol. For n² = 2, **T = t √(2g/a)**. The candidate T = t √(g/a) in Note 277 is wrong.
- pp. 314–315: the surge front was recorded in overhead view. The start of motion was uncertain, so records were time-shifted to a common time at a finite spread; Table 2 footnote gives Z = 1.44.
- p. 317, Table 2, n² = 2, a = 2¼ in., mean times: Z = 2.33 at T = 1.98; Z = 2.56 at T = 2.20; Z = 3.67 at T = 2.97; Z = 3.89 at T = 3.11. Linear interpolation gives **Z ≈ 2.351 at T = 2** and **Z ≈ 3.717 at T = 3**.
- Wróbel, University of Twente thesis (2006), §7.2, eq. (7.3), https://ris.utwente.nl/ws/files/6087205/thesis_Wrobel.pdf , uses the same T for the front and notes that a thin leading layer runs ahead of the bulk flow.
- DimensionLab, https://dimensionlab.org/validation/ryuchi/free-surface-dam-break , also uses T = t √(2g/a). Its wide bands (2.55 ± 0.75, 3.9 ± 1.2) are centred above the original tabulated values, so replace them.

Adaptive dam break, a = 0.25 m, tank 6a long. Bulk front: interpolated position where column depth crosses 0.1a. Tip: bottom-row leading edge, using bottom cells with C > 0.05.

| Cells across a | Precision | Bulk Z(2) | Bulk Z(3) | Tip Z(2) | Tip Z(3) | Max E/E₀ | End E/E₀ | Mean CG |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| 8 | f64 | 2.352 | 3.539 | 2.375 | 3.590 | 1.00000 | 0.84147 | 65.8 |
| 16 | f64 | 2.326 | 3.621 | 2.521 | 3.875 | 1.00000 | 0.88584 | 127.7 |
| 8 | f32 | 2.352 | 3.539 | 2.375 | 3.590 | 1.00000 | 0.84147 | 44.5 |
| 16 | f32 | 2.326 | 3.621 | 2.521 | 3.873 | 1.00000 | 0.88407 | 85.4 |

The centre of mass fell in every run, from 0.2500 m to about 0.085–0.088 m.

**f32 projection failure.** At step 115 of the fine f32 adaptive run, the projected divergence reached **194.5 s⁻¹**, although CG returned a relative residual of 7.87e-6 after 182 iterations. Restarting that whole run with cold pressure on every step reduced the worst divergence to 1.62e-4 s⁻¹. Other fine runs were clean: f64 worst 9.2e-10 s⁻¹. Therefore check the actual divergence after projection and retry from a saved intermediate velocity with a cold or restarted solve; if it still fails, raise and roll back.

Shallow Ritter comparison (report-only), reservoir depth 0.5 m, t = 0.4 s: mean absolute depth error over −0.5 c₀ ≤ (x − x₀)/t ≤ c₀ was 0.0657 of the reservoir depth in both precisions. The 0.05 m depth front reached 4.835 m.

## 4. Rigid bodies (OQ-S70-2, OQ-S70-3)
**Fixed-body buoyancy.** Upright 0.25 m box in a 1 m pool of initial depth 0.53 m. Forces are divided by ρ_f g V. The analytic reference is \`computeSubmergedProps\` from marine-hydro3d.

| Cells per m | Ratio | Analytic submerged fraction | Cell-centre pressure force | Face-extrapolated force | Voxel submerged fraction |
| --- | --- | --- | --- | --- | --- |
| 16 | 0.25 | 0.2500 | 0.4950 | 0.3700 | 0.3700 |
| 16 | 0.50 | 0.5000 | 0.7450 | 0.6200 | 0.6200 |
| 16 | 0.75 | 0.7500 | 0.9950 | 0.8700 | 0.8700 |
| 16 | 2.00 | 1.0000 | 1.2500 | 1.0000 | 1.0000 |
| 32 | 0.25 | 0.2500 | 0.3075 | 0.2450 | 0.2450 |
| 32 | 0.50 | 0.5000 | 0.5575 | 0.4950 | 0.4950 |
| 32 | 0.75 | 0.7500 | 0.8075 | 0.7450 | 0.7450 |
| 32 | 2.00 | 1.0000 | 1.0575 | 0.9950 | 0.9950 |

f32 agreed with these values to the displayed precision. Total pressure at fluid cell centres overestimates buoyancy, as Note 270 found for fully submerged spheres. Extrapolating hydrostatic pressure by h/2 to the body face removes that part; the remaining error is the difference between voxel and analytic submerged volumes.

**Displacement strategies.** Kinematic boxes moved for 0.2 s. "Pockets" counts missing liquid, in cell volumes, more than one cell below the initial surface.

| Strategy | Max pockets, floating box upward / downward | Max pockets, submerged box right / up / down |
| --- | --- | --- |
| 0: leave uncovered cells empty | 0.000 / 3.999 | 1.360 / 4.000 / 3.155 |
| 1: transfer only newly displaced liquid into uncovered underwater cells | 0.000 / 3.999 | 1.345 / 0.000 / 3.157 |
| 2: as 1, plus refill uncovered underwater cells from the surface | 1.000 / 3.999 | 1.074 / 0.000 / 3.109 |
| 3: as 2, plus account in transport for volume swept by moving body faces | 0.615 / 0.233 | 0.257 / 0.246 / 0.027 |

Skipping body faces in VOF transport removes liquid in front of an advancing body, because the pressure field pushes liquid away while no liquid enters through the body face. Strategy 3 adds a swept-volume exchange through a temporary ledger, which is returned to the liquid during rasterization. It reduced the downward floating-box pockets from 3.999 to 0.233 cells. It is not perfect: moving a floating box upward briefly left 0.615 cells, whereas strategies 0 and 1 left none in that case. All strategies conserved liquid.

**Dynamic bodies.** Released near equilibrium and simulated for 3 s. Values below are mean submerged fractions over the second half.

| Setup | 0.25 | 0.50 | 0.75 | 2.00 |
| --- | --- | --- | --- | --- |
| 16/m, no correction, strategy 2 | 0.2220 | 0.4414 | 0.6731 | sank to floor |
| 16/m, face correction, strategy 2 | 0.2944 | 0.4194 | 0.8214 | sank to floor |
| 16/m, face correction, strategy 3 | 0.2823 | 0.5646 | 0.7225 | sank to floor |
| 16/m, face + analytic correction, strategy 3 | 0.2511 | 0.4781 | 0.7261 | sank to floor |
| 32/m, face + analytic correction, strategy 3 | 0.2487 | 0.5020 | 0.7491 | sank to floor |

The same resolved cases in f32 gave 0.2487, 0.5020 and 0.7491. Density-2 bodies settled at centre z = 0.125 m on the floor with no added collider. f32 and f64 trajectories can diverge later without breaking conservation: at 16/m, ratio 0.5, analytic correction, final fractions were 0.4345 (f64) and 0.3102 (f32).

Adopt the corrected buoyancy in free-surface mode only: apply hydrostatic face extrapolation consistently in the coupled right-hand side and body update, then add ρ_f g (V_analytic − V_voxel) from the local free surface, with the same feedback into the coupled solve. Keep Slice 68 behavior when the mode is disabled.

**Heave and settling.** At 32/m the measured first full oscillation periods for ratios 0.25, 0.5 and 0.75 were 1.136, 1.160 and 1.274 s. The first two values nearly coincide, and voxel transitions make the traces irregular, so these probes do not establish the draft 15% heave gate. The inferred added-mass coefficients from one projection at 32/m were 0.58, 0.68, 0.77 and 0.86 for ratios 0.25, 0.5, 0.75 and 2. Undamped oscillation also exceeded the draft requirement that the centre later stay within 0.5 h: at 32/m the ranges of vertical motion over the second half were 0.356, 0.555 and 0.720 h.

**Predictor.** The Slice 68 predictor treats the whole body as submerged. A ratio-0.5 body released in air was at z bottom 0.6059 m after 0.1 s with the legacy predictor, versus 0.5985 m with no predictor or the fractional predictor. Replace it with the fractional submerged-volume predictor.

**Water entry.** Before any coupling face existed, free-fall velocity error was 1.9e-16 relative f64 and 2.1e-7 f32. However, coupling began at **t = 0.105 s**, while the geometric bottom reached the initial water level at **t = 0.190 s**. The partially filled surface cell fills the entire binary boundary cell, so a falling body meets the liquid up to almost one cell early. Define the free-fall gate up to the first raster coupling, and record the gap between raster and geometric contact.

**Level rise.** In the fractional-predictor entry trace, the surrounding level rose from 0.5300 m to 0.5863 m at t = 0.4 s. The body bottom was at 0.3739 m, so the submerged length was 0.2124 m. For a settled bath the corresponding rise would be 0.2124 × 0.25 / 0.75 = 0.0708 m; measured rise was 0.0563 m. The bath was still disturbed, so this probe does not establish the settled-level gate.

**Dam-driven crate.** At t = 0.35 s a dam break over a shallow wet bed moved a density-0.5 crate **2.913 h** downstream in both precisions; the same crate in still water did not move. The downstream bed was shallow, and this crate remained on the floor, so the production gate should still use a floating crate in deeper water.

**Coupled projection, zero gravity.** Body momentum and pressure impulse agreed exactly to printed precision in both precisions (relative differences 0). Summing the reaction impulses on the liquid side left relative residuals of 1.2e-16 f64 and 3.2e-8 f32. Total liquid momentum change was different, (1.872e-4, 8.005e-4), because walls and free surfaces also carry momentum.

## 5. Sealed components, extremes, walls and cost (OQ-S70-4, OQ-S70-5)
- 8³ domains with fill 0, 0.0001, 0.5, 0.98 and 1 remained finite and conserved volume in both precisions. At fill 0.98 the partially filled top layer touches the ceiling, so the whole component is sealed; its pressure gauge is then the closed-system mean rather than a free-surface pressure.
- A sealed box beside an open pool: union-find detected one sealed component. With a compatible right-hand side, the existing global CG solve worked: divergence 6.2e-13 f64 / 3.7e-6 f32. A component-wise penalty through \`cgSolveOp\` gave 1.5e-12 / 2.3e-6. With an incompatible sealed right-hand side, existing CG diverged (relative residual 7.8e4 f64, 15.2 f32). Detect sealed components and check their compatibility before solving; reject incompatible components with rollback. Compatible sealed components may be solved, but rejecting all mixed sealed cases in the first version is also acceptable.
- A body launched at 5 m/s into a side wall stopped at x = 0.875 m with **zero penetration** in both precisions. Use post-step containment by convex support; it avoids creating and removing static wall colliders.

| 3D grid | f64 ms/step | f64 mean CG | f32 ms/step | f32 mean CG |
| --- | --- | --- | --- | --- |
| 16³ | 17.16 | 64.2 | 13.97 | 22.1 |
| 24³ | 62.09 | 92.9 | 45.47 | 29.6 |
| 32³ | 147.09 | 122.2 | 117.85 | 49.2 |

These are uninstrumented for transient allocations: the prototype creates temporary arrays each step. Retained heap memory did not grow over the measured steps, which does not prove zero allocations. A 120-step 32³ run would take roughly 18 s in this prototype; keep routine tests at 16³–24³ and split files to meet 120 s.

## 6. Cartograph findings
- \`.cartograph/departments\` contains only woodworking. The library still has 60 widgets; no grid VOF transport widget was found.
- Installed sources are identical to the library for all four widgets.
- \`universal-mac-grid-poisson3d-nim\` **1.1.0**: \`applyPoisson\`, \`divergenceMac\`, \`subtractGradientMac(g, mask, h, scale, p, u, v, w)\`, \`cgSolve\`, \`cgSolveOp(g, mask, rhs, x, tol, maxIter, s, op)\`, \`projectMac\`. \`cgSolveOp\` accepted both a ghost-corrected right-hand side and extra diagonal/component terms. It still has no built-in weighted or inhomogeneous Dirichlet boundary. Add backward-compatible ghost RHS/gradient helpers in 1.2.0 so both sides use the same ghost values.
- \`universal-rigid-face-coupling-nim\` **1.0.0**: \`addFace\`, \`faceVelocity\`, \`gatherWrench(bc, p)\`, \`scatterJT\`, \`applyLowRank\`, \`applyInvMass\`, \`closedSurfaceResidual\`. Reuse unchanged.
- \`universal-union-find-nim\` **1.0.0**: \`initUnionFind\`, \`find\`, \`unite\`, \`connectedComponents\`. Exposed \`parent\` and \`rank\` arrays allowed in-place reset in the probe. Add a small reset API or use preallocated BFS; do not call allocating \`connectedComponents\` each step.
- \`universal-marine-hydro3d-nim\` **1.0.0**: \`makeBoxHull\`, \`computeSubmergedProps(hullLocal, q, pos, nPlane, dPlane, s)\`, \`computeAnalyticSphereSubmergedProps\`. Used as the independent box-submergence reference.
- Keep the planned extraction of \`universal-vof-transport3d-nim\`, including the swept-volume exchange at moving solid faces.

## 7. Revised gates (f64 and f32)
Retain S70-8 and S70-10 unchanged. Replace or amend the others as follows.

- **S70-1 Transport.** Keep volume ≤ 1e-12 f64 / 1e-5 f32 and bounds 0 ≤ C ≤ 1 within 1e-12 / 1e-6. Use the slab, disk and sphere above, translating and reversing through a vortex. Compressive L1 must be at most half the donor-cell L1 on each translated sphere.
- **S70-2 Hydrostatics.** Keep all draft hydrostatic thresholds with adaptive ghost pressure. Include axes other than −z through the world path at build time; these probes covered −z only.
- **S70-3 Standing waves.** Keep 32-column minimum and amplitude 0.01 d. Frequency error ≤ 8% f64 / 10% f32 for all three depths, and lower than the same depth at 16 columns. Amplitude after two periods between **50% and 120%** of initial amplitude. Use compressive transport and semi-Lagrangian advection.
- **S70-4 Dam break.** Use **T = t √(2g/a)**. Primary front: bottom-row leading edge, the farthest column whose bottom-cell C > 0.05, measured at (i + C) h. At 8 and 16 cells across a, primary front within **±20%** of **2.351 at T = 2** and **3.717 at T = 3**. Also report the interpolated bulk front where column depth crosses 0.1a, and require that bulk front to advance and remain within the same ±20%. Keep volume, advancing-front, falling centre-of-mass and energy checks. Add a divergence check immediately after projection: max |div| ≤ 1e-5 s⁻¹ f64 / 1e-2 s⁻¹ f32, with retry on failure.
- **S70-5 Floating bodies.** Require at least 8 cells across the body's width and height for the equilibrium test, or report 4-cell results separately. Mean submerged fraction within 0.08 of ρ_s/ρ_f for 0.25, 0.5 and 0.75. Replace the unmeetable undamped settling requirement: during the second half, the range of centre motion ≤ **1.5 h**, and the body must not leave the pool. Density 2 sinks and rests on the floor within 1e-4 h. Heave period is **report-only** for the first build; compare with 2π √((m + m_a)/(ρ_f g A_wp)) using m_a measured from a small velocity impulse.
- **S70-6 Water entry.** Free-fall acceleration relative error ≤ 1e-6 f64 / 1e-4 f32 **until the first coupling face appears**. Record first coupling and first geometric contact; their separation along gravity must be ≤ **1.5 h**. For level rise, insert or lower a body into a pool and compare the change in surrounding mean level with the change in submerged volume divided by free area: within 10% or 0.25 h. Count ledger plus grid liquid in conservation. Dam break must move a floating crate downstream by > 1 h relative to still water. Add displacement checks: prescribed submerged motion of a box; missing liquid below the surface reported per case, with no liquid remaining inside solid cells.
- **S70-7 Coupled exchange.** Keep the existing momentum-exchange tolerances for the uncorrected zero-gravity projection. With gravity and buoyancy correction, report the correction impulse separately.
- **S70-9 Adversarial sweep.** Keep the sweep. Include a sealed component with an incompatible boundary condition, and a nearly full layer touching the ceiling. Require finite state or a graceful rollback.

## 8. Open questions
- **OQ-S70-1:** answered for this prototype by adaptive ghost pressure; confirm at freeze.
- **OQ-S70-2:** correction is needed; face extrapolation plus analytic/voxel difference is recommended.
- **OQ-S70-3:** strategy 3 is the best tested overall; some underwater pockets remain near sinking bodies.
- **OQ-S70-4:** detect sealed components and reject incompatible ones; freeze whether compatible mixed components are allowed.
- **OQ-S70-5:** use post-step containment.
- **OQ-S70-6:** resolved from the original paper.
- **OQ-S70-7:** f32 warm-started CG can return a small recursive residual while leaving large divergence; freeze the actual-divergence check and retry policy.

## 9. Next (Cycle 278, Slot 2 — spec freeze)
1. Freeze adaptive ghost pressure, compressive VOF transport, semi-Lagrangian velocity advection and the corrected body buoyancy, including the exact coupling equations.
2. Freeze body displacement with swept-volume ledger, including ledger hashing and rollback, and define handling when a body first enters the liquid.
3. Freeze sealed-component policy, wall containment and the f32 divergence retry.
4. Freeze revised gates S70-1..10, especially body resolution, water-entry contact and the Martin & Moyce normalization and front definitions.
5. Freeze widget changes and packaging: mac-grid-poisson3d 1.2.0, new vof-transport3d, unchanged rigid-face-coupling and marine-hydro3d, and union-find reset or BFS.
6. Write the cycle 279 build plan and list of world-level end-to-end tests.
