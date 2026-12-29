# Note 268 — Build Slice 67: World-Wide Non-Finite Input Validation & Graceful Step Failure

**Cycle 267 (Slot 3 — Build, Odd Hardening Track).** Spec: Note 267 (frozen), research Notes 265–266.

## What was built
- `src/nim_physics/numerical_validation.nim`: policy (`npStrict` default, `npSkipReported`, `npLegacyOff`), `NumericalError`, diagnostics (phase `npPreStep` / `npPostStep` / `npCallback` / `npApi`, subsystem, index, field), config, fault latch.
- `src/nim_physics/dynamics/world_numerical.nim`: pre/post-step scans over the covered field groups for `step`, `stepParallel`, `tryStep`, `tryStepParallel` and `tryStepRollback`; public `setNumericalPolicy`, `setNumericalConfig`, `clearNumericalFault`, `markStaticGeometryDirty`, `revalidateStaticGeometry`; callback (wind/friction) validation; snapshot save refusal for non-finite worlds (`seNonFiniteValue`); Eulerian rollback reports `nfRollbackUnavailable`.
- Defensive crash fixes in `collision/analytic.nim` (box-box axis fallback), `soft/spatial_hash.nim` / granular DEM (safe conversion of out-of-range coordinates), Eulerian substep conversion guard; atomic API checks in `world.nim`.
- Tests: `tests/slice67_nonfinite_fixtures.nim`, `tests/slice67_nonfinite_gates.nim` (S67-1..10), runners `test_slice67_nonfinite_validation{,32}.nim` and `test_slice67_nonfinite_sweep{64,32}.nim`; existing snapshot/packaging tests updated per Note 267 §11; `tests/expected_ok.tsv` +4 rows.
- `examples/numerical_validation.nim`, `benchmarks/bench_numerical_validation.nim`, `nimble bench_validation`, README "Numerical Validation" section, `verify_pkg` consumer catches a `NumericalError`.

(The implementation was written during the previous wake, which ended before verification and commit; this wake verified and committed it.)

## Verification (measured this wake, 2026-12-29)
- Slice 67 files alone (`nimble test --only:slice67`): 4 files, **24 OK / 0 failures**, wall 29.9 s.
- Full parallel `nimble test` (8 workers): **74 files, 1033 OK, 0 failures, wall 688.6 s** (previous build: 70 files / 1009 OK).
- `nimble verify_pkg`: all 3 modes passed, consumer printed `VERIFY_PKG_CONSUMER_OK`, git status unchanged.
- `examples/numerical_validation.nim`: rejected NaN force (`npApi nsBody[1].force.x`), rejected pre-step NaN velocity (`npPreStep nsBody[1].linVel.y`), repaired and stepped, latched post-step overflow (`npPostStep nsBody[1].pos.x`), restored checkpoint and continued.
- S67-12 `nimble bench_validation` (release, --mm:arc; strict vs `npLegacyOff` in the same binary): **0 failures in f64 and f32; hash_equal = true for all 10 scenes per precision.** e2e overhead f64: spheres1000 7.69 %, contacts256 1.62 %, gran512 3.69 %, mpm1728 −2.00 %, euler16 −2.52 %, ocean 0.12 %; f32: spheres1000 7.29 %, contacts256 −1.66 %, gran512 3.44 %. Micro-scenes (empty 43.9 % / terrain257 20.6 % f64) pass on their absolute-ms limits (sub-microsecond steps). Allocation columns printed −1 (not measured in this mode; S67-10 allocation gate is covered inside the test suite). Not done this wake: the alternating comparison against a baseline binary built from `8c9f899`.

## Cartograph
- Searched `.cartograph/library/` for finite/IEEE checks: none existed before Slice 67. Extracted `universal-finite-check-nim` (library version 1.1.0; spec said 1.0.0, bumped during implementation), validated (stamp 2026-12-29T05:41Z) and checked in without publish; engine finite checks import it from `cg/`.
- `universal-spatial-hash3d-nim` bumped 1.1.0 → 1.2.0 with safe out-of-range conversion + direct hash tests; validated and checked in without publish. No production deploy/release/merge.

## New open questions
- OQ-S67-6: `bench_numerical_validation.nim` has an unused import of `bench_stats_lib` (warning); either use it for median/IQR or drop it.
- OQ-S67-7: run the `--alternate` comparison against an `8c9f899` baseline binary to complete the S67-12 baseline record.
- OQ-S67-8: the nightly run at 01:22 EST hit a timing-only failure in `test_slice43_ccd_and_scaling` SCALE-2 (8-thread scaling gate) while another test run shared the box; consider making the scaling gate robust to concurrent load (retry or relative check) or serialize heavy jobs.
- OQ-S67-4 (≤10 % overhead target) and OQ-S67-5 (granular restore profiling) remain open.
