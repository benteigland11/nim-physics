# 369 — Build Slice 90 / DF-1 landed (Cycle 359, Slot 3, Even Creative Track): F-16 6-DOF flight core

Date: 2027-01-01. Implements the frozen spec in `vault/368-df1-spec-freeze.md`, using notes 366 and 367 for context.

## What was built
- `src/nim_physics/flight/`: ISA 1976 geometric and geopotential atmosphere, legacy F-16 atmosphere, generic nonuniform table lookup, and an original Nim implementation of the reduced F-16 aerodynamic and engine models with embedded numerical values. `THIRD_PARTY_F16.md` records provenance and replacement procedure.
- Each aircraft is one dynamic compound rigid body in `PhysicsWorld` with explicit mass and principal-axis inertia (`buildCompoundShapeWithMass`). Constant uniform wind, serial and parallel-team hooks, energy ledger, state hashing, fault latching, and lifecycle handling are in `dynamics/world_flight.nim` and `flight/flight_state.nim`. Active aircraft disable island-parallel stepping. Saving and rollback of flight worlds fail explicitly.
- Level and steady-turn trim, longitudinal modes, a minimal 60 Hz autopilot, and time-based command schedules. Thrust inversion examines both power segments, so the non-monotonic 50,000 ft low-Mach case returns power 0 for the idle thrust.
- Compound rotational CCD now reads the compound shape through a pointer instead of copying it each frame. This removed 120 allocations over 120 flight steps and applies to all compound CCD bodies.
- Additional public diagnostics: `flightIslandEligibleForTest`, `flightIslandRuns`, `worldHasFlight`, `clearWorldFlight`, `aircraftLastWrench`, and `aircraftLastEntry`. No frozen public signature was changed.
- Tests `test_df1_model` (G1–G7), `test_df1_world` (G8–G15), and `test_df1_scene` (G17), in f32 and f64, plus `examples/f16_flight_180s.nim`. Tracked test-config inventory: 117 → 120.
- DF-1b remains deferred: `flight_take.json` export, FLGT snapshots and rollback, fuel burn, climbing-turn trim, legacy elevator extrapolation and 3-D tables, FlightWorld facade, and multithreaded flight evaluation. DF-1 writes diagnostic CSV/JSON only; it does not provide the film's `flight_take.json` handoff.

## Gate results
G1–G15 and G17 passed in f32 and f64. World and scene gates run through public `step` or `stepParallel`. The output below is from the release test binaries after extracting the table widget.

```text
G1 f64: max temperature error 0.000487 K; max relative error 4.127e-05; tropopause jumps 3.154e-06, 2.854e-06; legacy sea-level density 1.225055
G2 f64: published asymmetric control tables, full-control mirror difference 1.820000e-03
G2 f64: 21 aircraft tables checked; maximum mirror error 0.000e+00
G3 f64: max sea-level thrust error 7.958e-13 lbf; continuity 0.3788 lbf; 50,000 ft idle inversion power 0.000
G4 f64: 17 cases; maximum coefficient error 4.219e-15
G5 f64: Concordia alpha 0.046526 rad; 160 ft/s alpha 35.0143 deg; ISA alpha 2.6723 deg; max residual 1.374e-11; 40 ft/s trsNoConvergence
G6 f64: short -0.908132+/-1.447111i; phugoid -0.005719+/-0.066150i; CG 0.35/0.38 0.0976/0.6563; ISA short -0.9067+/-1.4460i
G7 f64: 2, 3, 4, 6, 9 g left and right; max residual 4.941e-11; max mirror error without engine momentum 0.000043 deg; infeasible thrust 17154.30 lbf
G1 f32: +/-1 m pressure/density change 3.156e-04, 2.856e-04; f64 reference 3.154e-04, 2.854e-04
G1 f32: max temperature error 0.000501 K; max relative error 4.096e-05; tropopause jumps 7.845e-05, 7.092e-05; legacy sea-level density 1.225055
G2 f32: published asymmetric control tables, full-control mirror difference 1.820002e-03
G2 f32: 21 aircraft tables checked; maximum mirror error 0.000e+00
G3 f32: max sea-level thrust error 7.003e-04 lbf; continuity 0.3785 lbf; 50,000 ft idle inversion power 0.000
G4 f32: 17 cases; maximum coefficient error 1.340e-07
G5 f32: Concordia alpha 0.046526 rad; 160 ft/s alpha 35.0143 deg; ISA alpha 2.6723 deg; max residual 3.890e-07; 40 ft/s trsNoConvergence
G6 f32: short -0.908132+/-1.447111i; phugoid -0.005719+/-0.066150i; CG 0.35/0.38 0.0976/0.6563; ISA short -0.9067+/-1.4460i
G7 f32: 2, 3, 4, 6, 9 g left and right; max residual 1.945e-06; max mirror error without engine momentum 0.000043 deg; infeasible thrust 17154.30 lbf
G8 f64: collider 2.035e-15 m; inertia relative 1.701e-16; RK4 rate error 0.002474 rad/s; plain-body difference 0.000e+00; energy losses 492.277, 124.523, 31.177 J
G9 f64 trim: [1: altitude 0.45982 m, speed 0.05702 m/s, discrete 6.653e-08 J, physical 149219.322 J/0.42399%] [2: altitude 0.22983 m, speed 0.02850 m/s, discrete -9.748e-08 J, physical 74565.248 J/0.21191%] [4: altitude 0.11489 m, speed 0.01425 m/s, discrete -4.408e-08 J, physical 37271.543 J/0.10593%] [8: altitude 0.05744 m, speed 0.00712 m/s, discrete 9.732e-08 J, physical 18633.004 J/0.05296%] convergence order 1.0005
G9 f64: contact discrete residual 0.000000 J; external edit 1705185.422 J (expected 1705185.422); wind thrust difference 0.000000e+00 N
G10 f64 controller updates: 24x1=48 24x4=120 30x1=60 30x4=120 48x1=96 48x4=120 60x1=120 60x4=120 120x1=120 120x4=120 240x1=120 240x4=120
G10 f64: control box asleep after 5 s: true
G10 f64: CG 0.35 max pitch 3.1164 deg; max altitude deviation 1.3971 m
G10 f64: CG 0.38 max pitch 3.0324 deg; max altitude deviation 1.0939 m
G11 f64: pre-DF-1 baseline hash 3900888187063820036
G13 f64: team substeps 720; hashes equal true; hash 16853509552614651361
G14 f64: 120 warm steps, allocations 0, deallocations 0
G15 f64: 48/48 cases healthy; 12/12 parallel cases identical; max quaternion norm error 2.220e-16; 756 breakpoint evaluations
G8 f32: collider 1.450e-06 m; inertia relative 1.891e-07; RK4 rate error 0.002475 rad/s; plain-body difference 0.000e+00; energy losses 492.261, 124.595, 31.364 J
G9 f32 trim: [4: altitude 0.01562 m, speed 0.00000 m/s, discrete -1.018e-08 J, physical 2551.361 J/0.00725%]
G9 f32: contact discrete residual 0.000000 J; external edit 1705185.584 J (expected 1705185.584); wind thrust difference 0.000000e+00 N
G10 f32 controller updates: 24x1=48 24x4=120 30x1=60 30x4=120 48x1=96 48x4=120 60x1=120 60x4=120 120x1=120 120x4=120 240x1=120 240x4=120
G10 f32: control box asleep after 5 s: true
G10 f32: CG 0.35 max pitch 3.1164 deg; max altitude deviation 1.3970 m
G10 f32: CG 0.38 max pitch 3.0324 deg; max altitude deviation 1.0939 m
G11 f32: pre-DF-1 baseline hash 11155185753649170946
G13 f32: team substeps 720; hashes equal true; hash 16737040493561179784
G14 f32: 120 warm steps, allocations 0, deallocations 0
G15 f32: 48/48 cases healthy; 12/12 parallel cases identical; max quaternion norm error 1.261e-07; 756 breakpoint evaluations
G14 f32/f64: altitude difference 0.099267 m; speed difference 0.014230 m/s
```

- **Data cross-check:** the embedded 18 aerodynamic tables (744 values) exactly match the Caltech Fortran source and matching DAVE-ML data tables. The 3 engine tables (108 values) exactly match Caltech. Caltech SHA-256 `06f744f56d132d01230677ea5418be1e9156f80fb69e8cca5ab87aca19b0bbed`; DAVE-ML SHA-256 `6da3fad6192ebf2bd16170c379890df5db03e67a00e9bbdd1b58646803491e73`. The 17 DAVE-ML check-case fixture was checked against the DAVE-ML extraction. No third-party source files were committed.
- **G8:** the f32 comparison with a plain rigid body initially differed by up to 1.276e-5 rad/s (limit 1e-6). Creating the plain body renormalized its quaternion, so the two bodies started from slightly different orientations. The test now restores the aircraft's exact stored orientation and world inverse inertia on the plain body. The final difference is zero in both precisions; the tolerance is unchanged.
- **G11:** both precisions retain the pre-DF-1 non-flight baseline hashes recorded before implementation. Lifecycle, stale IDs, and explicit snapshot/rollback refusal checks passed.
- **G12:** invalid-input, configuration, and strict-envelope fault checks passed in both precisions.
- **G13:** 720 team substeps per precision; serial and team hashes identical; removing aircraft makes island-parallel stepping eligible again.
- **G15:** atmosphere expectations use geopotential altitude. Geometric −1,000 m is H = −1,000.157 m, which correctly raises `ffAtmosphere`; geometric 20,000 and 20,001 m remain below H = 20,000 m. Where the authored input lies exactly on an angle or low-speed boundary, the test permits a flag difference caused by rotating the velocity only if the recovered value is within rounding distance of that boundary. An f64 case at 5 m/s recovered a speed just below 5 m/s and α just below −10°.

## Test deviations from Note 368
- **G1 f32 tropopause:** Note 368 samples ±1 m and requires a relative change ≤ 2e-4. The physical atmosphere changes by 3.156e-4 (pressure) and 2.856e-4 (density) over those 2 m, consistent with f64 values 3.154e-4 and 2.854e-4. The f32 test compares the ±1 m values with f64 and applies the unchanged 2e-4 limit at ±0.25 m, where pressure and density changes are 7.845e-5 and 7.092e-5.
- **G2 mirroring:** the published lateral-control tables DLDA, DLDR, DNDA, and DNDR are asymmetric in β. Full mirroring differs by up to 0.00182. The original tolerance is retained for zero lateral controls, β = 0, and symmetrized copies of those control tables. CX, CZ, CY, and Cm symmetry is checked for every mirrored case. The published data were not altered.
- **G2 f32 engine interpolation:** idle thrust crosses zero. Normalizing the interpolation error by a near-zero reference gave 3.6e-5, above 2e-6. For f32 engine tables only, the error is normalized by the largest local corner magnitude, with the same 2e-6 factor. Other tables retain the frozen normalization.

## 180 s proof-of-viability scene
`examples/f16_flight_180s.nim both all` flew two F-16s for 180 s per run: A at reference mass, B at 1.15× mass and inertia. Default timing is 60 Hz × 4 substeps (10,800 outer steps, 43,200 team substeps). Each aircraft has 1,801 samples at 10 Hz. All runs below passed. Wall times in the first table are those stored in the latest JSON output for each run (the example run or a later default test run), so they are indicative only. The complete example, including extended rate variants and reruns, ran immediately before the table extraction; the default six runs were repeated afterward and all final hashes were unchanged.

| Run | Wall (s) | Serial/team substeps | Final hash |
|---|---:|---|---|
| f64_baseline_60hz_4sub_parallel | 0.965 | 0/43200 | 17610652545242189723 |
| f64_baseline_60hz_4sub_serial | 0.374 | 43200/0 | 17610652545242189723 |
| f64_crosswind_60hz_4sub_parallel | 0.872 | 0/43200 | 12287458254629985383 |
| f32_baseline_60hz_4sub_parallel | 0.877 | 0/43200 | 11129848435492779864 |
| f32_baseline_60hz_4sub_serial | 0.387 | 43200/0 | 11129848435492779864 |
| f32_crosswind_60hz_4sub_parallel | 0.860 | 0/43200 | 8730687269641365377 |
| f64_baseline_30hz_8sub_parallel | 0.512 | 0/43200 | 15325221047526536608 |
| f64_baseline_120hz_2sub_parallel | 0.980 | 0/43200 | 9249680547511927761 |
| f64_baseline_60hz_8sub_parallel | 1.326 | 0/86400 | 2914967096434900923 |

| Run | Aircraft | Gain at 20 s (m/s) | Alt. at 50 s (m) | Turn loads 2/3/4 g | Final alt. (m) | Min alt. (m) | Physical residual J (%) | Discrete residual J |
|---|---|---:|---:|---|---:|---:|---|---:|
| f64_baseline_60hz_4sub_parallel | A | 78.588 | 997.959 | 1.9940/2.9817/3.9311 | 398.281 | 297.848 | 1563086.221 (0.10188%) | -0.000014 |
| f64_baseline_60hz_4sub_parallel | B | 78.552 | 998.052 | 1.9912/2.9854/3.9373 | 398.444 | 298.235 | 1799502.322 (0.10555%) | 0.000002 |
| f64_baseline_60hz_4sub_serial | A | 78.588 | 997.959 | 1.9940/2.9817/3.9311 | 398.281 | 297.848 | 1563086.221 (0.10188%) | -0.000014 |
| f64_baseline_60hz_4sub_serial | B | 78.552 | 998.052 | 1.9912/2.9854/3.9373 | 398.444 | 298.235 | 1799502.322 (0.10555%) | 0.000002 |
| f64_crosswind_60hz_4sub_parallel | A | 78.588 | 997.959 | 1.9940/2.9817/3.9311 | 398.281 | 297.848 | 1563084.491 (0.10104%) | -0.000005 |
| f64_crosswind_60hz_4sub_parallel | B | 78.552 | 998.052 | 1.9912/2.9854/3.9373 | 398.444 | 298.235 | 1799510.088 (0.10643%) | 0.000011 |
| f32_baseline_60hz_4sub_parallel | A | 78.588 | 997.958 | 1.9940/2.9817/3.9312 | 398.281 | 297.848 | 1567890.658 (0.10220%) | -0.000009 |
| f32_baseline_60hz_4sub_parallel | B | 78.554 | 998.052 | 1.9912/2.9854/3.9373 | 398.444 | 298.235 | 1799657.235 (0.10556%) | 0.000005 |
| f32_baseline_60hz_4sub_serial | A | 78.588 | 997.958 | 1.9940/2.9817/3.9312 | 398.281 | 297.848 | 1567890.658 (0.10220%) | -0.000009 |
| f32_baseline_60hz_4sub_serial | B | 78.554 | 998.052 | 1.9912/2.9854/3.9373 | 398.444 | 298.235 | 1799657.235 (0.10556%) | 0.000005 |
| f32_crosswind_60hz_4sub_parallel | A | 78.588 | 997.959 | 1.9940/2.9817/3.9311 | 398.281 | 297.848 | 1568607.390 (0.10139%) | -0.000008 |
| f32_crosswind_60hz_4sub_parallel | B | 78.554 | 998.052 | 1.9912/2.9854/3.9373 | 398.444 | 298.235 | 1804637.396 (0.10673%) | -0.000009 |
| f64_baseline_30hz_8sub_parallel | A | 78.588 | 997.959 | 1.9940/2.9817/3.9311 | 398.281 | 297.848 | 1563085.213 (0.10188%) | -0.000002 |
| f64_baseline_30hz_8sub_parallel | B | 78.552 | 998.052 | 1.9912/2.9854/3.9373 | 398.444 | 298.235 | 1799500.973 (0.10555%) | 0.000004 |
| f64_baseline_120hz_2sub_parallel | A | 78.588 | 997.959 | 1.9940/2.9817/3.9311 | 398.281 | 297.848 | 1563086.474 (0.10188%) | -0.000002 |
| f64_baseline_120hz_2sub_parallel | B | 78.552 | 998.052 | 1.9912/2.9854/3.9373 | 398.444 | 298.235 | 1799502.660 (0.10555%) | 0.000003 |
| f64_baseline_60hz_8sub_parallel | A | 78.579 | 997.909 | 1.9942/2.9821/3.9316 | 398.226 | 297.806 | 781746.652 (0.05092%) | 0.000004 |
| f64_baseline_60hz_8sub_parallel | B | 78.550 | 998.007 | 1.9913/2.9858/3.9378 | 398.395 | 298.195 | 899983.270 (0.05276%) | 0.000008 |

| Precision | Aircraft | Initial E (J) | Final E (J) | ΔE (J) |
|---|---|---:|---:|---:|
| f64 | A | 60947912.885 | 191971830.650 | 131023917.765 |
| f64 | B | 70090099.817 | 223208213.067 | 153118113.250 |
| f32 | A | 60947919.167 | 191971376.692 | 131023457.524 |
| f32 | B | 70090095.947 | 223208060.764 | 153117964.817 |

| Baseline ledger channel (J) | f64 A | f64 B | f32 A | f32 B |
|---|---:|---:|---:|---:|
| fwThrust | 805603057.126 | 895947894.066 | 805598033.837 | 895947753.082 |
| fwAero | -676140976.908 | -744627969.851 | -676141218.461 | -744628132.514 |
| fwAeroMoment | -1248.739 | -1313.350 | -1248.574 | -1313.045 |
| fwEngineMoment | -0.000 | -0.000 | 0.000 | 0.000 |
| dwThrust | 805648268.368 | 895996528.187 | 805645003.961 | 895994369.322 |
| dwAero | -674959738.015 | -743264090.033 | -674957242.422 | -743262510.558 |
| dwAeroMoment | 1.379 | 2.049 | 1.532 | 2.365 |
| dwEngineMoment | -0.018 | 0.019 | 0.002 | -0.043 |
| dwGravity | -8626750.079 | -9937857.068 | -8626425.364 | -9937438.395 |
| dwPotential | 8962137.480 | 10323532.148 | 8962121.339 | 10323544.431 |
| dwExternal | 0.000 | 0.000 | 0.000 | 0.000 |
| dwBaseRemainder | -1.415 | -2.115 | -1.586 | -2.366 |
| dwOther | 0.065 | 0.063 | 0.064 | 0.060 |
| dwExternalEdit | 0.000 | 0.000 | 0.000 | 0.000 |

- Serial and parallel-team final hashes and 30 s sampled hashes are identical at each precision. Separate parallel reruns in both precisions produced identical hashes and samples. Golden hashes in `tests/test_df1_scene.nim` were measured on Linux x86_64 with Nim 2.4.4.
- Crosswind (0, 0, 5) m/s shifted both aircraft east by about 900 m while preserving the flight-quality results.
- Refinement from 4 to 8 substeps reduced physical residuals from 1,563,086.221 to 781,746.652 J for A and from 1,799,502.322 to 899,983.270 J for B.
- f64 baseline α ranges: A −0.3434° to 10.7496°, B −0.2819° to 12.3942°. Maximum Mach: 0.7035 and 0.7030. Maximum |β| during the measured turn windows: 0.0818° and 0.0825°. Final bank is 0.0000° at the printed precision. `ffControlSaturated` can occur during commanded deceleration; it is not one of the forbidden envelope flags.
- f32 versus f64 RMS differences, baseline A / B: airspeed 0.000182 / 0.000627 m/s, altitude 0.000781 / 0.000774 m. Crosswind A / B: airspeed 0.000194 / 0.000632 m/s, altitude 0.000952 / 0.000843 m.
- Without moving the origin, the final baseline f32 position differs from f64 by 0.0370 m for A and 0.1172 m for B. f64 final positions A and B: (5052.940, 398.281, 17300.788) and (4939.474, 398.444, −17297.131) m.
- The four-worker team path was slower than serial on this small scene; it is used to verify equivalence of the two kernels.

## Runtime and full suite
Standalone release runtime, excluding compilation: model 0.005 s (limit 10 s), world 0.731 s (limit 20 s), scene 4.402 s (limit 40 s). These measurements are recorded in `tests/time_budget.tsv`.

Initial full suite (`publish.sh run-locked -- nimble test`, started 2027-01-01 22:14 CST): **165 files, 1,538 [OK], 5 failed files**, runner wall time **2206.0 s** (wrapper wall time 2209 s), exit 1.

All five failed files were rerun individually on an otherwise idle machine after the full suite finished, and all five failed again:
- `test_slice67_nonfinite_validation`, `test_slice67_nonfinite_validation32`, `test_slice67_nonfinite_sweep32`, and `test_slice67_nonfinite_sweep64` failed to compile. DF-1 added enum-indexed flight arrays (`array[FlightWork, float64]` and related arrays), while the generic `setPath` helper in `tests/slice67_nonfinite_fixtures.nim` always indexed arrays with an `int`. The helper now converts the bounds-checked ordinal path index to the array's enum index type. Existing integer-indexed access is unchanged, and enum-indexed fields remain reachable by the non-finite tests.
- `test_slice39_packaging_and_dedup` (9 [OK], 1 failed) still expected the pre-DF-1 Cartograph widget inventory. Its exact counts were updated from 67 to **68** total widgets and from 65 to **66** active `src/` widgets because DF-1 added and imports `universal_multilinear_table_nim`. That widget was added to the expected active list; the check still requires exact counts and zero deferred widgets.

No test was skipped and no tolerance was loosened. After the fixes, all five files passed when rerun individually: 9 [OK] in each of the two Slice 67 validation files, 3 in each of the two Slice 67 sweep files, and 10 in Slice 39.

Final full suite (`publish.sh run-locked -- nimble test --resume`): **165 files, 1,563 [OK], 0 failures**, runner wall time **791.6 s** (wrapper wall time 794 s), exit 0. Four files were reused from the successful individual reruns and 161 files ran again; most prior results were invalidated because the runner's resume key includes the overall source tree. DF-1 results: `test_df1_model` 14 [OK], `test_df1_world` 17 [OK], `test_df1_scene` 5 [OK], covering f32 and f64; the final scene hashes match those recorded above. G16 therefore passed.

The initial run used warning-mode time budgets and exceeded the 600 s suite target. The final resumed run was exempt from the full-suite budget check; nine per-file budget warnings remained. See OQ-DF-24.

`nimble verify_pkg` **passed** (exit 0) in **88 s**: all 3 modes passed — local clean `nimble install -y`, git-URL install into a temporary snapshot, and `nimble develop`. Each external consumer printed `VERIFY_PKG_CONSUMER_OK` with the same hash `11564594493944467145`, and git status was unchanged.

## Cartograph
- `.cartograph/library` and `.cartograph/departments` were already linked. A repeated search for multilinear, bilinear, and interpolation widgets found no generic nonuniform multilinear table; the curve-validation widget was retained for test curve analysis.
- Reused through `cg/` imports or existing engine adapters: aerodynamics3d (ISA atmosphere and viscosity), inertia3d (principal axes and world inertia), quat3d, rigid_rotation (existing world integrator), variable_mass3d (`gimbalStep`), fp_state_hash (determinism), finite_check, drivetrain (`ledgerRelativeResidual`), curve_validation (convergence order), gen_arena (body handles), and bench_stats (allocation tests).
- Extracted **universal-multilinear-table-nim v1.0.0**, with f32/f64 tests and an example. `cartograph validate` passed and the widget was checked into the local library without publishing. `src/nim_physics/flight/aero_tables.nim` now imports `cg/universal_multilinear_table_nim/src/multilinear_table_lib` and only adapts the flight API, preserving `FlightError`. No Cartograph deployment, release, or merge was changed.

## New open questions
- **OQ-DF-20:** should lateral-control mirroring use the asymmetric published tables, or a symmetrized aerodynamic dataset for film continuity? DF-1 preserves the published asymmetry.
- **OQ-DF-21:** extract `universal-bounded-newton-nim` from the trim solver and, optionally, `universal-lagged-actuator-nim`.
- **OQ-DF-22:** the four-worker team kernel is slower than serial for the two-aircraft scene; measure whether distributing flight evaluation across workers in DF-1b helps larger formations.
- **OQ-DF-23:** integrate DF-1 into the film only after DF-1b adds `flight_take.json` and its event stream; DF-1 provides diagnostic CSV/JSON only.
- **OQ-DF-24:** the initial DF-1 full suite took 2206.0 s against a 600 s target, and changing two test files left only 4 of 165 files reusable by `--resume`. Investigate compile-time growth and finer-grained resume invalidation.
- Existing OQ-DF-14 (Stevens & Lewis book values) and the residual licensing risk of OQ-DF-15 remain.
