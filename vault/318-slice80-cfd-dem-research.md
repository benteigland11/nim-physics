# Note 318 — Cycle 316 (Slot 0): Slice 80 research, Even Creative Track — unresolved CFD-DEM (granular grains two-way coupled to the Eulerian MAC grid)

## Track and choice
Build Slice 80 is even, so it is a Creative slice. Hardening items from Slice 79 (OQ-S79-3/4/10, OQ-S78-8/9) wait for Slice 81.
The engine has a granular DEM (`granular/dem.nim`, Slice 64: Hertz–Mindlin and rolling resistance) and an incompressible Eulerian MAC-grid fluid (`fluid/eulerian_grid.nim`, Slice 66) with two-way rigid-body coupling (Slice 68). The two do not talk to each other: grains feel no fluid and the fluid feels no grains. `grep -i 'ergun|fluidiz|voidage|felice|CFD-DEM'` hits only `fluid/multiphysics_world.nim` (particle-flake settling in the PBF world) and old notes. No grid-based volume-averaged particle–fluid coupling exists.
Question for Slice 80: **can DEM grains and the MAC-grid fluid exchange momentum through a void-fraction (volume-averaged) model, so the engine reproduces settling, hindered settling and fluidized beds within the accuracy of the published closures?** This gives sediment in water, sand blown by wind and fluidized beds, and it is testable against closed forms and long-standing correlations.

## Model (unresolved CFD-DEM, cells larger than grains)
1. **Void fraction** ε per cell: 1 − (grain volume deposited in the cell)/(cell volume). Deposit with the same trilinear weights used to sample the fluid at the grain, so deposit and sample are transposes of each other. Clamp ε to [ε_min, 1] (ε_min ≈ 0.3, about random close packing; spec freeze fixes the value). Cells should be several grain diameters wide; this is a common rule of thumb in CFD-DEM practice, not a sourced number, so probes measure the error against cell/diameter ratio.
2. **Formulation.** Zhou, Kuang, Chu & Yu (JFM 2010) compare model A (pressure-gradient force on the particle, fluid momentum carries ε) and model B (fluid momentum without ε in front of the pressure gradient) and show both are fine for fluidization when consistent. Slice 80 picks one: proposed **model B-style source coupling** on the existing incompressible solver with the fluid continuity written as ∇·(ε u) = −∂ε/∂t. Two ways to impose that are probed (OQ-S80-1): (a) constant-coefficient Poisson with the ε terms moved into the right-hand side, (b) face-ε weighted Poisson (variable coefficient). Option (b) needs the MAC Poisson widget to accept face weights.
3. **Drag closures** (per grain, relative velocity w = u_f − v_p, Re_p = ρ_f ε |w| d / μ):
   - Schiller–Naumann for isolated grains: C_D = 24/Re (1 + 0.15 Re^0.687) for Re < 1000, 0.44 above.
   - Di Felice (1994) for dense suspensions: F = ½ C_D ρ_f (π d²/4) ε² |w| w · ε^(−χ), χ = 3.7 − 0.65 exp(−(1.5 − log10 Re)²/2), with C_D = (0.63 + 4.8/√Re)² (Dallavalle).
   - Ergun/Wen–Yu (Gidaspow switch) as an optional third closure, only if the probe shows Di Felice misses the packed-bed pressure drop.
4. **Buoyancy and pressure gradient**: −V_p ∇p sampled at the grain (model A) or −V_p ρ_f g (model B). Added mass, Basset history and lift (Saffman, Magnus) are out of scope for this slice and listed as open questions.
5. **Time integration of drag**: grain relaxation time τ_p = ρ_p d²/(18 μ) is often far smaller than the fluid step (0.1 mm sand in water: τ_p ≈ 1.5 ms). Use a semi-implicit linear drag update per grain, v' = (v + Δt (β/m) u_f)/(1 + Δt β/m), with β frozen at the start of the step. This is unconditionally stable for the drag term. The fluid receives exactly −(m/Δt)(v' − v)_drag, spread with the same trilinear weights, so the exchange conserves momentum to round-off.
6. **Substepping**: DEM runs at its own stable step (`granularTimestep`), several DEM steps per fluid step; drag force is held from the fluid step (standard CFD-DEM coupling interval, Kloss et al. 2012) or the implicit update is applied per DEM substep. Spec freeze decides after probes measure the momentum residual of each.

## Analytical and correlation checks to carry into the spec
- **Stokes settling** (single grain, Re < 0.1): v_t = (ρ_p − ρ_f) g d² / (18 μ). Target: within 2 % in f64 and f32 when the box is wide enough; also report the wall-correction trend.
- **Intermediate-Re settling**: v_t from solving the Schiller–Naumann force balance by bisection; within 3 % for Re 1–500.
- **Hindered settling** (Richardson & Zaki 1954): U/U_t = ε^n with n = 4.65 (Re < 0.2), 4.4 Re^−0.03 (0.2–1), 4.4 Re^−0.1 (1–500), 2.4 (> 500). Periodic box, uniform suspension, ε in {0.6, 0.7, 0.8, 0.9}; target within 15 % (Di Felice was fitted to this kind of data).
- **Packed bed, below fluidization**: Ergun pressure gradient ΔP/L = 150 μ (1−ε)² U/(ε³ d²) + 1.75 ρ_f (1−ε) U²/(ε³ d). Target within 20 % (Di Felice vs Ergun are different fits).
- **Fluidized, above U_mf**: ΔP = bed buoyant weight per area, (ρ_p − ρ_f)(1 − ε) g L = W_buoyant/A. This is a force balance, so target within 5 %.
- **Minimum fluidization velocity**: Wen & Yu (1966): Re_mf = sqrt(33.7² + 0.0408 Ar) − 33.7, Ar = ρ_f (ρ_p − ρ_f) g d³ / μ². Target: U_mf found from the ΔP-vs-U knee within 25 %.
- **Momentum ledger**: per fluid step, Δ(P_fluid + P_grains) − (gravity + boundary impulses) = 0 to ≤ 1e−12 relative (f64), ≤ 1e−5 (f32). The exchange term alone must cancel to round-off. Include a planted control: perturb one deposit weight and the gate must fail.
- **Adversarial sweep**: density ratio ρ_p/ρ_f from 1.05 (glass beads in water-glycerol range) to 2000 (sand in air); d from 0.1 mm to 5 mm; cell/d from 1.5 to 8; Δt from 1/60 to 1/2000 s. Must stay finite, ε within [ε_min, 1], no grain faster than the analytical terminal velocity by more than 10 % in quiescent fluid.
- **Determinism**: serial vs stepParallel bit-identical at 1, 4 and 8 workers; snapshot round-trip of grain + fluid + ε state gives the same hash.
- **End-to-end**: every case runs through the real fluid and granular step APIs (a coupled `stepCfdDem` or equivalent world entry point), not hand-called kernels.

## Cartograph search (this cycle)
Library (`.cartograph/library/universal/`, 62 widgets) candidates:
- `universal-mac-grid-poisson3d-nim` (cgSolve, cgSolveOp, divergenceMac): reuse for the projection; `cgSolveOp` with an extra operator is the hook for option (b) face-ε weights. Check whether it accepts per-face coefficients before the spec freeze.
- `universal-hertz-mindlin-contact-nim`: already used by DEM; unchanged.
- `universal-fluid-coupling3d-nim` v1.22.0: description lists "two-way porous rigid/soft/articulation Darcy-Forchheimer drag" and a "monolithic Darcy diagonal helper", but no proc name in its lib matches darcy/forchheimer (grep). Find the actual entry points during probes before claiming reuse.
- `universal-spatial-hash3d-nim`: grain neighbour search, already used.
- No drag-closure or void-fraction widget exists. Extraction candidate: `universal-cfd-dem-closures-nim` (Schiller–Naumann, Di Felice, Ergun, Wen–Yu, Richardson–Zaki, semi-implicit drag update, transposed trilinear deposit/sample). Pure Nim, no foreign pragmas, so it fits the Cartograph Nim rules (unlike det libm, OQ-S79-6).
No department matches (only `woodworking`).

## Open questions for Cycles 317–318
- **OQ-S80-1:** constant-coefficient Poisson with ε source terms vs face-ε weighted Poisson: which keeps ∇·(εu) + ∂ε/∂t small and gets the fluidized-bed ΔP right? Probe both on a 1D-like column.
- **OQ-S80-2:** hold drag per fluid step or update it per DEM substep? Measure momentum residual and cost.
- **OQ-S80-3:** smoothing of ε (trilinear only vs an extra diffusion pass) when cell/d is below about 3.
- **OQ-S80-4:** how grains meet the MAC grid's solid cells and the Slice-68 rigid bodies (grains inside rigid-body cells, grain-wall contact vs fluid no-slip).
- **OQ-S80-5 (deferred):** added mass, Basset history force, Saffman and Magnus lift.
- **OQ-S80-6:** does GranularSystem already have a parallel step that is bit-identical to serial? Check before promising the 1/4/8-worker gate.

## Sources
- Z. Y. Zhou, S. B. Kuang, K. W. Chu, A. B. Yu, "Discrete particle simulation of particle–fluid flow: model formulations and their applicability", J. Fluid Mech. 661 (2010): https://www.cambridge.org/core/journals/journal-of-fluid-mechanics/article/abs/discrete-particle-simulation-of-particlefluid-flow-model-formulations-and-their-applicability/573177312329F5F2D359D18FBBD60A59
- R. Di Felice, "The voidage function for fluid-particle interaction systems", Int. J. Multiphase Flow 20 (1994): https://www.sciencedirect.com/science/article/pii/0301932294900116
- C. Kloss, C. Goniva, A. Hager, S. Amberger, S. Pirker, "Models, algorithms and validation for opensource DEM and CFD–DEM", Prog. Comput. Fluid Dyn. 12 (2012): https://www.inderscienceonline.com/doi/abs/10.1504/PCFD.2012.047457
- Y. Tsuji, T. Kawaguchi, T. Tanaka, "Discrete particle simulation of two-dimensional fluidized bed", Powder Technology 77 (1993): https://www.sciencedirect.com/science/article/abs/pii/0032591093850107
- C. Y. Wen, Y. H. Yu, "A generalized method for predicting the minimum fluidization velocity", AIChE J. 12 (1966): https://doi.org/10.1002/aic.690120343
- J. F. Richardson, W. N. Zaki, "Sedimentation and fluidisation: Part I", Trans. Inst. Chem. Eng. 32 (1954) (copy: https://web.iitd.ac.in/~sbasu/CHL331/R-Z1.pdf)
- S. Ergun, "Fluid flow through packed columns", Chem. Eng. Prog. 48 (1952).
- L. Schiller, A. Naumann, "Über die grundlegenden Berechnungen bei der Schwerkraftaufbereitung", Z. Ver. Dtsch. Ing. 77 (1933).
