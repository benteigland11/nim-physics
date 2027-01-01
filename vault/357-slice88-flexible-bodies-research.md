# 357 — Slice 88 research (Cycle 348, Slot 0, Even Creative Track): reduced flexible bodies in a floating frame

Date: 2027-01-01, 14:13 ET wake. Build Slice 88 is even, so it is on the Creative Physics track.

## Question selected
Every body the engine has is either rigid or a full-resolution deformable: XPBD soft bodies, cloth, Cosserat rods, MPM. Engineering multibody users routinely need **slender or stiff structures that move a lot but deform a little**: crane jibs and booms, excavator arms, robot links, wind-turbine and helicopter blades, spacecraft appendages, vehicle frames. Commercial and research codes model these as **reduced flexible bodies in a floating frame of reference (FFR)**. A rigid frame carries the large motion, and a few shape modes describe small elastic deformation. Cost is independent of mesh size. Candidate for Slice 88: an FFR flexible body type that is a first-class participant in `PhysicsWorld.step()` (gravity, joints, tendons and contact at its boundary nodes), built from a built-in beam finite-element model so no external FE import is needed.

## Sources read this wake
- **Project Chrono, "Floating Frame of Reference" manual** (api.projectchrono.org/manual_fea_ffrf.html), read in full this wake. Design points:
  - a mean-axis frame, with inertia invariants computed once from the FE mass matrix (citing Zwölfer & Gerstmayr, Acta Mechanica 232, 2021);
  - Craig–Bampton reduction: static shapes for retained boundary coordinates plus fixed-interface modes, with optional static shapes for gravity deformation;
  - boundary nodes with zero mass carry joints, loads and contact;
  - an alternative Herting reduction with free-free modes (ChCmsAssembly);
  - HHT with a direct solver recommended for integration.
- **Trindade & Sampaio, "Dynamics of Beams Undergoing Large Rotations Accounting for Arbitrary Axial Deformation"** (cimec.org.ar, Mecánica Computacional), read this wake:
  - They confirm that linearized FFR models (premature linearization, no geometric stiffening) predict the bending frequency *falling* with spin rate, reaching zero for thin beams at about 10 rad/s.
  - A steady-state axial model gives the one-term estimate ω² = (162/13)·EI/(ρAL⁴) + (9/52)·ψ̇².
  - Test case: E = 79.8 GPa, ρ = 2690 kg/m³, b = 25 mm, h = 4 mm, L = 400 mm, clamped base driven with ψ̇ = 50t (0 ≤ t < 1), 50(2 − t) (1 ≤ t < 2), 0 afterwards.
  - It cites Kane, Ryan & Banerjee (1987, J. Guidance 10(2):139–151) and Simo & Vu-Quoc (1987, JSV 119(3):487–508) for the original stiffening observation.
- **Existence confirmed only (title and venue from search results; not read this wake):**
  - Kane, Ryan & Banerjee 1987 (AIAA doi 10.2514/3.20195);
  - Sharf, "Geometric stiffening in multibody dynamics formulations", J. Guidance (AIAA doi 10.2514/3.21473);
  - Wallrapp 1994, "Standardization of flexible body modeling in multibody system codes, Part I: Definition of Standard Input Data";
  - "Modal reduction procedures for flexible multibody dynamics", Multibody System Dynamics (Springer).
  Numbers from these papers must not be used until they are read.
- **Not verified:** the Kane spin-up parameters (often quoted as L = 10 m, T = 15 s; unconfirmed) and the exact Southwell coefficients for rotating cantilevers. Searches this wake did not reach a readable primary source. Slot 1 must either read them or rely on the independent references below.

## Proposed method (draft, to be probed in slot 1)
1. **Source model:** a 3-D Euler–Bernoulli beam FE (12-DOF elements, consistent mass) with a clamped or free interface at chosen nodes. Its generalized eigenproblem K φ = ω² M φ is solved by Cholesky of M, reduction to a standard symmetric problem, then cyclic Jacobi, in float64 at construction time, with results stored in T.
2. **Reduction:** Craig–Bampton, with interface static constraint modes plus the first m fixed-interface modes (default m = 4–8), orthonormalized on the reduced mass.
3. **Floating frame:** tangent (clamped-interface) frame first, because it fits the joint-attachment use case; mean-axis frame as an option. Precompute the standard inertia invariants (mass, first moment, the S-matrices for coupling and the quadratic-velocity terms) in float64.
4. **Geometric stiffening:** add the modal geometric stiffness K_G(σ) from axial stress caused by inertial and gravity loads. The σ is computed per step from the rigid-frame acceleration and angular velocity (the "substructure with prestress" approach discussed by Sharf; to verify when read). The linear-FFR mode without K_G stays available as the negative control.
5. **Time integration inside step():** the floating frame runs through the existing rigid pipeline, with the contact/joint solve using the reduced body's instantaneous inertia. Modal coordinates use an implicit (θ or HHT-α) step coupled to the frame accelerations. Energy ledger: elastic, kinetic (rigid + modal + coupling), external work, numerical dissipation.
6. **Interfaces:** boundary nodes move as frame pose + Σ φ_i q_i. Joints, tendons and contact attach there; forces project back onto the frame and the modes through φᵀ.

## Verification ideas (to be frozen in slot 2)
- Non-rotating cantilever frequencies against the Euler–Bernoulli analytic values βₙL = 1.87510, 4.69409, 7.85476 (textbook characteristic-equation roots; slot 1 must re-derive them from cos βL · cosh βL = −1 in code, not quote them); static tip deflection PL³/(3EI).
- **Rotating-beam frequency with an independent reference:** a fine FE of the rotating Euler–Bernoulli beam with centrifugal axial tension, solved as its own eigenproblem and not sharing code with the FFR path. Compare with the one-term Trindade–Sampaio formula as a sanity band. Negative control: the linear FFR frequency must fall with ψ̇.
- Trindade–Sampaio 0–2 s spin profile: tip deflection stays bounded and returns to small oscillation after spin-down, matching the fine reference. Linear FFR must show the spurious softening.
- Free-floating flexible body: energy and linear/angular momentum conservation; modal energy exchange with no drift beyond the integrator bound.
- Determinism (serial, parallel, snapshot restore), f32 and f64, zero steady allocations.
- Adversarial sweep: slenderness (L/h 20–2000), spin rates up to and beyond the linear-model critical speed, number of modes m = 1–12, step sizes 60–960 Hz, mass ratios of attached payloads.
- **Candidate viability scene (to refine):** a tower-crane jib (about 40 m, steel box section) slewing 90° in 20 s with a hanging 2 t payload on a tendon, braking hard, with the jib-tip deflection and payload sway coupled. Alternative: a wind-turbine blade spin-up with gravity and BEMT loads, reusing the aerodynamics module.

## Cartograph search (this wake)
- Listed all 70 universal widgets in .cartograph/library/universal. **No** dense symmetric eigen solver, beam FE, modal-reduction or FFR widget exists.
- Related pieces: universal-vibro-panel3d-nim has analytic Kirchhoff plate modes only, no eigen solver; universal-cosserat-rod3d-nim is a full-resolution rod and could serve as the independent reference for large-deflection checks; universal-featherstone-aba-nim could later carry flexible links in articulations; universal-tendon3d-nim for the crane hoist; universal-fp-state-hash-nim and universal-bench-stats-nim as usual.
- Dense Cholesky exists twice: in src/nim_physics/fluid/multiphysics_world.nim (`factorDenseCholesky`) and in universal-fluid-coupling3d-nim (`factorDenseCholeskyFc`).
- Extraction candidates for the build: **universal-sym-eigen-nim** (generalized symmetric eigen via Cholesky + cyclic Jacobi), and possibly **universal-flex-modal3d-nim** (beam FE, Craig–Bampton, inertia invariants), both pure kernels with tests. Check again for duplication before creating them.

## Open questions for slots 1–2
See OPEN_QUESTIONS, section Slice 88: OQ-S88-1 to OQ-S88-6.
