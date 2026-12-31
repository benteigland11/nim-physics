# 322 — Build Slice 80 attempt 2 (Cycle 319, Slot 3, Even Creative Track): unresolved CFD-DEM landed

Date: 2026-12-31. Resumed `slice80-wip` (7c8a28f) and merged main's Note 321 into it before further work.

## What was built
Slice 80 couples DEM grains to MAC-grid fluids through void fraction: `fluid/cfd_dem.nim`, `dynamics/world_cfd_dem.nim`, the CFDM snapshot section, `examples/fluidized_bed.nim`, the `cfd_dem_bed` benchmark scene and the S80-1..10 tests in f32 and f64 (see Notes 320–321). This wake resolved S80-10 and OQ-S80-11.

## S80-10 baseline measurement (f64, before changes)
Per-step values for steps 1–4, each normalized by the Schiller–Naumann terminal velocity.

| Case | grain 0 \|v_p\| | grain 0 \|u_f−v_p\| | grain 1 \|v_p\| | grain 1 \|u_f−v_p\| |
|---|---|---|---|---|
| ratio=1.05 d=0.0001 cell/d=1.5 dt=1/60 | 1.327, 1.323, 1.292, 1.311 | 0.603, 0.619, 0.631, 0.651 | 1.554, 1.530, 1.471, 1.456 | 0.883, 0.879, 0.866, 0.861 |
| ratio=1.05 d=0.0001 cell/d=1.5 dt=1/240 | 0.934, 1.141, 1.207, 1.241 | 0.511, 0.553, 0.570, 0.580 | 1.157, 1.347, 1.398, 1.423 | 0.756, 0.798, 0.811, 0.816 |
| ratio=1.05 d=0.0001 cell/d=3 dt=1/60 | 1.214, 1.320, 1.364, 1.386 | 1.012, 1.038, 1.051, 1.060 | 1.268, 1.345, 1.369, 1.375 | 1.100, 1.114, 1.117, 1.116 |
| ratio=1.05 d=0.0001 cell/d=3 dt=1/240 | 0.937, 1.086, 1.142, 1.183 | 0.872, 0.966, 0.979, 0.985 | 0.993, 1.142, 1.187, 1.218 | 0.939, 1.041, 1.051, 1.054 |
| ratio=2.5 d=0.0001 cell/d=1.5 dt=1/60 | 1.445, 1.806, 1.621, 1.262 | 0.837, 1.438, 1.620, 1.260 | 1.577, 1.492, 1.624, 1.290 | 0.963, 1.016, 0.725, 1.290 |
| ratio=2.5 d=0.0001 cell/d=1.5 dt=1/240 | 0.887, 1.178, 1.448, 1.562 | 0.507, 0.632, 0.776, 0.891 | 1.082, 1.325, 1.311, 1.343 | 0.708, 0.818, 0.789, 0.722 |
| ratio=2.5 d=0.0001 cell/d=3 dt=1/60 | 1.230, 1.431, 1.348, 1.503 | 1.030, 1.163, 1.119, 1.139 | 1.285, 1.410, 1.481, 1.470 | 1.121, 1.152, 1.248, 1.192 |
| ratio=2.5 d=0.0001 cell/d=3 dt=1/240 | 0.836, 1.063, 1.165, 1.248 | 0.775, 0.945, 0.997, 1.028 | 0.880, 1.101, 1.179, 1.247 | 0.829, 1.005, 1.049, 1.087 |
| ratio=2.5 d=0.0005 cell/d=1.5 dt=1/60 | 0.620, 1.030, 1.087, 0.956 | 0.482, 0.919, 1.087, 0.956 | 0.745, 0.998, 1.180, 1.036 | 0.629, 0.896, 1.181, 1.035 |
| ratio=2000 d=0.0001 cell/d=1.5 dt=1/60 | 0.296, 0.585, 0.863, 1.135 | 0.296, 0.585, 0.863, 1.135 | 0.298, 0.588, 0.872, 1.153 | 0.298, 0.588, 0.872, 1.153 |

The excess absolute speed was generally not a first-step spike that decayed. The initially quiescent fluid is set in motion by the two-way coupling: for ρp/ρf = 1.05, d = 0.1 mm, cell/d = 1.5, Δt = 1/60, the downward fluid velocity sampled by grain 0 was 0.725, 0.704, 0.661 and 0.660 v_t. In the same case grain 0's absolute speed was 1.327 on the first step while its slip was 0.603.

However, changing only the measured quantity would not have been honest: in the baseline, slip itself exceeded 1.1 in 5/81 cases, reaching 1.6199.
- **Transport splitting.** For ρp/ρf = 2.5, d = 0.1 mm, cell/d = 1.5, Δt = 1/60, step 2: after the final drag exchange grain 0 had slip 0.621. DEM then moved the grain from y/h = 1.926 to 0.617, where the fluid velocity was 0.407 v_t and slip became 1.362; the final fluid step raised slip to 1.403.
- **Wall sampling.** Grains on or beyond the bottom of the test tank (which has no DEM floor) sampled only the blocked wall face. No drag reaction reached the fluid and drag on the grain became ineffective: in the air case above, one subcycle changed grain 0's speed only from 1.137 to 1.135 v_t.
- **Shared cells.** Dividing the effective fluid mass by the number of grains sharing a cell reduced the drag applied by each sequential exchange.

## Changes
1. **End-of-step transport correction.** After DEM transport and the fluid step, `correctCfdDemTransport` compares the slip at the final grain position with the slip immediately after the last drag exchange. For a carrier change Δ that accumulates gradually, drag removes the fraction 1 − (1 − exp(−z))/z, with z = Δt β (1/m_p + response). That fraction of Δ is removed by an equal-and-opposite pairwise impulse, followed by a pressure reprojection to preserve continuity. The correction's momentum, work and kinetic-energy change are recorded; the additional projection's momentum change enters the periodic pressure ledger.
2. **Wall fallback.** If a normal-component stencil contains only blocked wall faces, both sampling and spreading use the nearest interior face of that component. Other stencils are unchanged.
3. **Sequential exchange mass.** The effective fluid mass is now 1 / max response. Note 320 specified division by the shared-cell grain count, which is a Jacobi under-relaxation. Because grains are processed sequentially and each sees the fluid updated by earlier grains, the actual response bounds the exchange: every component's fluid response is no larger than the maximum response used. S80-3 and S80-4 confirm momentum conservation, dissipation and slip ratios in (0, 1).

An experimental analytic exponential drag integration (pairwise, including external forces) did not resolve the baseline failure by itself: 10/81 cases still exceeded 1.1 absolute v_t, and 5/81 exceeded 1.1 in slip. It also broke S80-4 (slip ratio 1.022788) in a combined variant and worsened S80-6, so it was not retained. The original pairwise-implicit drag remains.

## Gate measurement decision
The spec's quiescent-fluid premise holds only at the start: two-way coupling makes the fluid move with the grains, and terminal velocity is defined by drag, which depends on relative velocity. S80-2 likewise measures relative slip. S80-10 therefore now checks |u_f − v_p| ≤ 1.1 v_t for all 81 original cases and still prints absolute speeds and the number of absolute-speed exceedances. The 1.1 limit is unchanged, and no case was removed. Nine additional isolated-grain control cases (three density ratios × three time steps, cell/d = 16) retain the original absolute-speed check with the same limit.

## Final results from the full suite
| Gate | f64 | f32 |
|---|---|---|
| S80-2 settling | worst slip error 3.4947e−3 | 3.6353e−3 |
| S80-3 momentum | full-step ≤ 1.4834e−16; exchange ≤ 2.4277e−18; planted control fails as intended | full-step ≤ 4.0575e−8; exchange ≤ 2.3315e−9 |
| S80-4 dissipation | exchange energy decreases in every case; slip ratios 0.847827–0.991598 | exchange energy decreases in every case; slip ratios 0.847827–0.991599 |
| S80-5 packed Ergun | 1.04261 / 1.01607 / 0.98162 | 1.04330 / 1.01607 / 0.98154 |
| S80-6 fluidized | ΔP relative error 1.0508e−2 / 4.0416e−2; knee 6.9843e−2 | 1.0516e−2 / 4.0406e−2; knee 6.9901e−2 |
| S80-7 hindered (ε = 0.6/0.7/0.8/0.9) | 5.8541e-02 / 4.2403e-02 / 1.1839e-02 / 9.1684e-03 | 6.1594e-02 / 3.9947e-02 / 1.1015e-02 / 9.3464e-03 |
| S80-8 continuity | closed 8.6835e−13; periodic 1.8421e−13 | closed 7.1697e−7; periodic 1.0007e−6 |
| S80-9 determinism | serial = parallel at 1/4/8 workers; snapshot continuation identical; 0 allocations over 60 steady steps, coupled and uncoupled | same |
| S80-10 adversarial | 81 cases, 0 nonfinite, 0 bad ε, 0 slip overspeed; max slip/v_t 1.003843; absolute speed still > 1.1 v_t in 9 cases (max 1.607517); 9 isolated controls max absolute 1.005832 | 81 cases, 0 nonfinite, 0 bad ε, 0 slip overspeed; max slip/v_t 1.003844; absolute speed still > 1.1 v_t in 9 cases (max 1.607516); 9 isolated controls max absolute 1.005832 |

Benchmark `cfd_dem_bed` (warm-up 60, 20 frames, hash validation repeated identically): f32 median 8.0471 ms/step, f64 median 10.6197 ms/step, **0.00 allocs/step** in both. Attempt 1 reported 6.32 / 7.83 ms/step; the additional correction and projection add cost.

Packaging: `nimble verify_pkg` → `=== verify_pkg: ALL 3 MODES PASSED (git status unchanged) ===`.

Full suite: `/workspace/nim-physics-publish/publish.sh run-locked -- nimble test` → `run_tests: wall 1415.9 s, files 135, [OK] 1240, failures 0`. All 12 Slice 80 test files passed. The correction adds one drag pass and one pressure projection per coupled substep; worlds without coupling do not run it.

## Cartograph
- Searched `.cartograph/library/` for exponential drag/relaxation, carrier-velocity or transport correction, entrainment, and drag generally. Matches were drag-related widgets such as universal-aerodynamics3d-nim, universal-marine-hydro3d-nim, universal-pbf-fluid3d-nim and the CFD-DEM and fluid-coupling widgets; none provided this MAC-grid transport correction.
- Reused: **universal-cfd-dem-closures-nim 1.0.0** (extracted in attempt 1), **universal-fluid-coupling3d-nim** (`evalPorousRigidDarcyImpulse`), **universal-mac-grid-poisson3d-nim** (`cgSolveOp`), **universal-hertz-mindlin-contact-nim**.
- **OQ-S80-11 resolved by bumping**, not reverting: **universal-spatial-hash3d-nim 1.2.0 → 1.3.0** contains the reusable merge-sort scratch, new repeated-query tests for f32 and f64, and an example of repeated steps. `cartograph validate` passed; checked in with `--no-publish` (local library only), then reinstalled into `cg/` with the CLI. The CLI install omitted three hidden metadata files present in the library; exact copies of those three files were restored from the library into `cg/`. Installed source, tests, examples and metadata match the library. No production deployment, release or merge was touched.
- No new widget extracted this wake: the transport correction is coupled to PhysicsWorld's DEM, fluid and ledger states and uses the existing widgets.

## Open questions
OQ-S80-10 and OQ-S80-11 resolved. Carried: OQ-S80-3 (ε smoothing), OQ-S80-4 (grains vs rigid-body solid cells), OQ-S80-5 (added mass, Basset, lift), OQ-S80-8 (bed-edge ε averaging). New OQ-S80-12: reduce the cost of the additional end-of-step correction and projection (`cfd_dem_bed` f32 8.0471 / f64 10.6197 ms/step versus 6.32 / 7.83 ms/step in attempt 1).
