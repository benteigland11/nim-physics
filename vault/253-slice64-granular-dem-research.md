# Note 253 — Slice 64 research: 3D granular Discrete Element Method (Hertz–Mindlin, rolling resistance, bulk-flow validation)

*Cycle 252 (Slot 0 — Build Slice 64 research, Even Creative Track). 2026-12-28.*

## 1. Why this domain
The engine has no physics for granular materials made of distinct grains. Rigid bodies use a 60 Hz soft-constraint impulse solver (`contactHertz` 30 Hz, solver.nim:33). That suits stacks, but it cannot reproduce Hertzian contact time, velocity-independent restitution, or rolling resistance. Those control angle of repose, silo pressure saturation and hopper flow. MLS-MPM (soft/mls_mpm.nim) handles granular material as a continuum, and PBF handles fluids. Neither resolves individual grains. A DEM subsystem fills that gap. It also adds a validation domain with hard published benchmarks (analytic contact mechanics plus bulk experiments), which follows backlog item 4's push toward external validation.

## 2. Models (sources)
- **Normal force, Hertz:** F_n = (4/3) E* sqrt(R*) δ^{3/2}, with 1/E* = (1-ν₁²)/E₁ + (1-ν₂²)/E₂ and 1/R* = 1/R₁ + 1/R₂. This is the standard form used by LAMMPS `pair granular hertz/material` (https://docs.lammps.org/pair_granular.html) and LIGGGHTS.
- **Normal damping, Tsuji et al. 1992:** F_d = −α sqrt(m* k_h) δ^{1/4} v_n, where k_h = (4/3)E* sqrt(R*). Source: Tsuji, Tanaka & Ishida, *Powder Technology* 71 (1992) 239, https://www.sciencedirect.com/science/article/pii/003259109288030L. The δ^{1/4} scaling makes the coefficient of restitution independent of impact speed, which the prototype confirms (§4). The α(e) map comes from a tabulated or bisection solve of the damped Hertz ODE. Antypov & Elliott, *EPL* 94 (2011) 50004 (https://iopscience.iop.org/article/10.1209/0295-5075/94/50004) give an analytic e(β) to cross-check in Slot 1. Their full text was not retrieved this wake, so their formula is **not yet used**.
- **Tangential, Mindlin–Deresiewicz with spring history:** k_t = 8 G* sqrt(R* δ), with a Coulomb cap μ|F_n|. The spring is rotated into the current tangent plane each step, and the cap is rescaled as in LAMMPS `mindlin_rescale` and LIGGGHTS `tangential_model_history.h` (https://github.com/CFDEMproject/LIGGGHTS-PUBLIC/blob/master/src/tangential_model_history.h). Validation target: the oblique-impact benchmark of Chung & Ooi / Thornton, Cummins & Cleary (https://www.researchgate.net/publication/225514307 ; *Powder Technology* 2011, https://www.sciencedirect.com/science/article/abs/pii/S0032591011000325). It gives tangential restitution and rebound spin against the normalised incidence angle, with the experiment of Kharaz, Gorham & Salman 2001 (https://www.sciencedirect.com/science/article/abs/pii/S0032591001002832).
- **Rolling resistance:** the elastic-plastic spring-dashpot model ("type C"). LAMMPS calls it `rolling sds`. Ai, Chen, Rotter & Ooi, *Powder Technology* 206 (2011) 269 (https://www.sciencedirect.com/science/article/abs/pii/S0032591010005164) recommend it over constant-torque models because it stays stable at rest. Twisting follows LAMMPS `twisting marshall`.
- **Stiffness reduction for interactive dt:** reducing E or G speeds up DEM because t_c ∝ E*^{-2/5}. Lommen, Schott & Lodewijks, *Particuology* 12 (2014), doi 10.1016/j.partic.2013.03.006, show that bulk behaviour stays acceptable above a test-dependent stiffness floor. The API will expose `stiffnessScale` and report the resulting t_c and recommended substep count. It will never reduce stiffness silently.

## 3. External / bulk benchmarks for the build gates
| Gate | Reference | Measure |
|---|---|---|
| Hertz contact time | closed form t_c = 2 (δ_max/v₀) ∫₀¹(1−x^{5/2})^{-1/2}dx, δ_max=(15 m* v₀²/(16 E* √R*))^{2/5} | rel. error vs analytic |
| COR independence | Tsuji 1992 | e spread over v₀ ∈ [0.01,10] m/s |
| Oblique impact | Chung & Ooi benchmark / Kharaz 2001 | tangential COR & spin vs normalised angle |
| Angle of repose | Zhou, Xu, Yu & Zulli, *Powder Technology* 125 (2002) 45, doi 10.1016/S0032-5910(01)00520-4 | repose angle trend vs μ_s, μ_r (trend gate; the numbers are to be read from the paper in Slot 1 before they are used) |
| Silo pressure saturation | Janssen 1895, translated by Sperl, *Granular Matter* 8 (2006) 59, https://link.springer.com/article/10.1007/s10035-005-0224-z | fit of base pressure p(H)=p∞(1−e^{−H/λ}) |
| Hopper discharge | Beverloo et al., *Chem. Eng. Sci.* 15 (1961) 260, https://www.sciencedirect.com/science/article/abs/pii/0009250961850306 | W = C ρ_b √g (D−kd)^{5/2}. DimensionLab's Suna validation page shows a GPU DEM fit of C 0.570, exponent 2.56, k 1.64 against targets 0.60/2.5/2 (https://dimensionlab.org/validation/suna/gpu-beverloo-discharge). That is a useful external comparison format. |

## 4. Prototype measurements (vault/prototypes/cycle252_hertz_tsuji_proto.nim, measured this wake)
Two-sphere normal impact, velocity Verlet, about 4000 steps per contact, f64 and f32:
- ∫₀¹(1−x^{5/2})^{-1/2}dx = 1.471638 (numerical, 2e5 midpoint steps after substitution).
- Contact duration matches the closed form to **+1.10e-4 relative** in every case (f64). That covers glass (63 GPa), steel (210 GPa) and rubber (5 MPa) at v₀ = 0.01/0.1/1/10 m/s. The constant offset is the exit-detection quantisation, about one step out of ~3600. f32 gives +8.5e-5…+1.6e-4. The undamped COR is 1.000000 (f64) and 1.00000 (f32).
- Tsuji damping on glass gives a COR that is **identical to 5 decimals across four decades of impact speed**: α=0.1→0.87229, 0.5→0.53941, 1.0→0.33047, 1.5→0.22055. This is the α→e map the build needs to invert.
- Stiffness/time-step consequence: glass at 1 m/s has t_c ≈ 15.7 µs, so a 20-steps-per-contact rule needs h ≈ 0.8 µs. At 60 Hz that is about 21,000 substeps per frame, so real-stiffness glass is offline-only. Rubber at 1 m/s has t_c ≈ 1.8 ms, which allows h ≈ 90 µs (about 185 substeps per 60 Hz frame). Hence `stiffnessScale` and an explicit dt advisor.

## 5. Proposed architecture (to be refined in Slots 1–2)
- New `src/nim_physics/granular/dem.nim`: `GranularSystem[T: SomeFloat]`, a SoA of spheres (pos, vel, ω, radius, inv mass, inv inertia, material id), a material pair table (E, ν, μ_s, μ_r, μ_twist, e → α), and a contact-history map keyed by (min id, max id). The history needs deterministic ordering, so it uses sorted flat arrays, not a Table.
- Broadphase: reuse the Cartograph widget `universal-spatial-hash3d-nim` v1.1.0 (`initSpatialHash3D`, `rebuild`, `queryPairs`), with cell = 2 r_max and filtering by r_i + r_j. Polydispersity above about 3:1 needs a multi-level grid (OQ-S64-2).
- Walls: grains against static geometry (planes, boxes, heightfield and triangle meshes through the existing static BVH) use the same Hertz–Mindlin law with R₂ = ∞. Two-way coupling with dynamic rigid bodies accumulates force and torque into the rigid body over the DEM substeps, then applies the average as an impulse per world substep. That is the pattern already used for MPM↔rigid (Slice 41 notes).
- Integration: velocity Verlet / symplectic Euler substeps inside `PhysicsWorld.step`, hooked like `stepEmSubstep` (world.nim:5762, 6419). A `granularSubsteps` count comes from the dt advisor.
- Snapshot: a future `GRAN` chunk. **Trap:** test_slice63 S63-6 uses **bit 12** as the "unknown bit → seBadFlags" probe, and MPM has reserved bit 11. A GRAN chunk would take bit 12, so S63-6 must move its probe to bit 13 when that happens. Rollback is out of scope for Slice 64 (OQ-S64-4). Until GRAN lands, an active granular system must report `seUnsupportedActiveSubsystem` unless allowPartial is set.

## 6. Cartograph search (this wake)
- Searched `.cartograph/library/` on disk for dem, granular, hertz, contact, spatial, neighbor and cell. Matches: `universal-spatial-hash3d-nim` (fits as the broadphase, uniform-radius pair query) and `universal-contact-manifold3d-nim` (rigid manifolds, not useful for sphere DEM). There is **no DEM or contact-law widget**.
- Departments: only `woodworking` and `modeling`, with no physics department.
- Extraction candidate: `universal-hertz-mindlin-contact-nim`, a pure contact law (normal, tangential with history, rolling, twisting; Tsuji α↔e map; t_c and dt advisor). It is engine-independent and testable against the analytic gates in §3, so it is a strong widget candidate, unlike the engine-specific codecs.

## 7. Draft gates (S64-1..8) — to be frozen in Slot 2
1. Hertz t_c vs closed form: ≤ 5e-4 relative in f64 and ≤ 1e-3 in f32 across 3 materials × 4 speeds, through `world.step`.
2. COR: Tsuji e(v₀) spread ≤ 1e-4 over 4 decades. The α(e) inverse round-trip error is ≤ 1e-4 for e ∈ [0.1, 0.99].
3. Oblique impact: tangential COR and rebound spin vs normalised angle within a tolerance (set in Slot 1 from benchmark data) of the Chung & Ooi / Thornton reference curves.
4. Energy: undamped and frictionless granular gas in a box conserves energy to a bound to be measured, and linear momentum exactly up to rounding without walls.
5. Rolling resistance: a sphere rolling on a plane stops at the distance the type-C model predicts, and stays stable at rest (no creep or jitter) for 10 s.
6. Bulk: Janssen saturation fit with R² above a set threshold, and a repose-angle trend that increases with μ_r. Both are trend or fit gates, with no invented absolute numbers.
7. Adversarial sweep: radius ratios 1:1 to 1:4, E from 1e6 to 1e10 Pa with stiffnessScale, impact speeds 0.01 to 30 m/s, and 0 to 10k grains. No NaN, and no overlap above 5% of the radius.
8. End to end: a falling-grain hopper discharging around a dynamic rigid box through `PhysicsWorld.step`. Check determinism (equal `worldStateHash` serial vs stepParallel T4) and momentum exchange balance between grains and the rigid body. Add a benchmark entry and `examples/granular_hopper.nim`.

## 8. Slot 1 (Cycle 253) checklist
- Prototype the tangential spring rotation and cap. Get the oblique-impact reference curves (reduced quantities from Thornton 2011 / Chung & Ooi) and set gate 3's tolerance from them.
- Read the Antypov & Elliott analytic e(β) or verify the α↔e bisection table.
- Measure the pair-query cost of spatial-hash3d at 1k/10k grains and decide whether a multi-level grid is needed.
- Prototype a 1-D Janssen column and measure the saturation length.

## Open questions raised
- **OQ-S64-1:** use velocity Verlet or symplectic Euler for DEM substeps, and should tangential history use the Vyas et al. 2025 "synchronized Verlet" correction (cited in the LAMMPS docs)?
- **OQ-S64-2:** handling polydispersity above 3:1 with the single-level spatial hash.
- **OQ-S64-3:** a stiffness-reduction floor per benchmark (Lommen 2014), and whether to warn or clamp.
- **OQ-S64-4:** a GRAN snapshot chunk (bit 12) and the S63-6 unknown-bit probe move.
