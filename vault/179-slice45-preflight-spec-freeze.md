# Note 179 — Build Slice 45 Pre-Flight Spec Freeze: External Validation, Curve-Validation Widget, PBF Lattice Helpers & Post-Slice-16 Benchmarks (Slot 2)

- **Cycle:** 178 (Slot 2 of Build Slice 45 — Odd Hardening & Usability Track)
- **Backlog Item:** Hardening & Usability Backlog #4 — *External validation & up-to-date `benchmarks/`*
- **Date:** 2026-12-24
- **Status:** Spec frozen & pre-flight verified (`f64` & `f32`, `--mm:arc` & `--mm:orc`, `0` steady-state allocs). Ready for Cycle 179 (Slot 3 — Build Slice 45).

## 1. Critical Integration Trap Caught in Slot 2 Audit

- **Gate 4 Truncation in `tests/test_slice39_packaging_and_dedup.nim`:** Auditing Gate 4 revealed that commit `81bef51` (Build Slice 42) accidentally truncated lines 300–334 of `tests/test_slice39_packaging_and_dedup.nim`, dropping `check benchImported`, `check activeSrc.len`, `ExpectedActiveSrc`, and `check deferred.len == 18`.
- **Slice 45 Mandatory Fix:** Restore the complete Gate 4 assertions and update the ledger to **41 total `cg/` widgets = 22 active `src/` + 1 bench (`universal_bench_stats_nim`) = 23 live-imported, 18 deferred**, adding `universal_mls_mpm3d_nim`, `universal_electromagnetics3d_nim`, and `universal_curve_validation_nim` to `ExpectedActiveSrc`.

## 2. Cartograph Widget Spec — `universal-curve-validation-nim` v1.0.0

Confirmed via `.cartograph/library/` scan (40 installed `cg/` widgets; `woodworking` only in `.cartograph/departments/`) that no curve-validation / experimental-dataset comparison / Richardson convergence widget exists.

- **Widget ID:** `universal-curve-validation-nim` (installed at `cg/universal_curve_validation_nim/src/curve_validation_lib.nim`)
- **Dependencies:** Nim stdlib `math` only (zero third-party deps, zero cross-widget imports).
- **Live-Import Wrapper (zero shadow duplication):**
  - New thin wrapper `src/nim_physics/validation.nim`:
    ```nim
    import cg/universal_curve_validation_nim/src/curve_validation_lib
    export curve_validation_lib
    ```
  - Re-exported from `src/nim_physics.nim` (`import ./nim_physics/validation; export validation`), so external consumers via `nimble verify_pkg` get the validation primitives out of the box and Gate 4 counts it as an active `src/` widget.
- **Frozen Public API (`T: SomeFloat`):**
  - `DataPoint*[T: SomeFloat] = object { x*, y*: T }`
  - `ReferenceCurve*[T: SomeFloat] = object { points*: seq[DataPoint[T]] }`
  - `CurveErrorMetrics*[T: SomeFloat] = object { count*: int; l1*, l2*, linf*, maxRelErr*, meanSignedBias*, minSignedRelErr*, maxSignedRelErr*: T; inBandCount*: int; allInBand*: bool }`
  - `ConvergenceFit*[T: SomeFloat] = object { order*, rSquared*: T; validPoints*: int }`
  - `func initReferenceCurve*[T: SomeFloat](pts: openArray[DataPoint[T]]): ReferenceCurve[T]` — insertion-sorts by `x`, raises `ValueError` on empty input or duplicate/non-increasing `x`.
  - `func evalCurve*[T: SomeFloat](curve: ReferenceCurve[T]; x: T): T` — O(log M) binary-search piecewise-linear interpolation with endpoint clamping, zero heap allocations.
  - `func validateAgainstCurve*[T: SomeFloat](samples: openArray[DataPoint[T]]; curve: ReferenceCurve[T]; minRelTol: T = T(-0.05); maxRelTol: T = T(0.05); relDenomFloor: T = T(1e-6)): CurveErrorMetrics[T]` — asymmetric relative tolerance band, safe denominator floor, zero heap allocations.
  - `func estimateConvergenceOrder*[T: SomeFloat](stepSizes, errors: openArray[T]): ConvergenceFit[T]` — OLS log-log slope `p` and `R^2` over positive `(h, err)` pairs, zero heap allocations.
- **Live Pre-Flight Probe Result (`-d:release -d:nimAllocStats`, `--mm:arc` & `--mm:orc`):**
  - `f64` & `f32`: **`0` heap allocations** over 1,000 `validateAgainstCurve` calls; `inBand = 3/3`, `maxRel = 0.04583`; exact convergence recovery `p1 = 1.0000`, `p2 = 2.0000`.

## 3. Opt-In PBF Lattice-Normalization & Uniform-Volume Boundary Helpers (`src/nim_physics/fluid/pbf_solver.nim`)

All three helpers are strictly opt-in so default `initPbfFluid` and all existing Slice 14–38 bit-exact hashes remain 100% unchanged:

1. `func computeCubicLatticeKernelSum*[T: SomeFloat](supportScale: T; kernelKind: FluidKernelKind = fkWendlandC2): T`
   - Evaluates dimensionless `sum_{k in Z^3, |k| < supportScale} W(|k|, supportScale)` using `initFluidKernel[T](supportScale, kernelKind)` and `evalW`.
   - Verified pre-flight values at `supportScale = 2.1`:
     - `fkWendlandC2`: `1.028097` (`f64` & `f32`)
     - `fkCubicSpline`: `1.002863` (`f64` & `f32`)
     - `fkPoly6Spiky`: `1.014802` (`f64`) / `1.014801` (`f32`)
2. `proc normalizeLatticeParticleMass*[T: SomeFloat](f: var PbfFluidSystem[T])`
   - Computes `lSum = computeCubicLatticeKernelSum(f.cfg.supportScale, f.cfg.kernelKind)`, sets `f.particleMass = (f.cfg.restDensity * sp * sp * sp) / lSum` and `f.invParticleMass = T(1) / f.particleMass`.
3. `proc setUniformStaticBoundaries*[T: SomeFloat](f: var PbfFluidSystem[T]; pts: openArray[Vec3[T]]; psiValue: T)`
   - Assigns `f.staticBoundaryPos = @pts`, fills `f.staticBoundaryPsi` with uniform `psiValue` (typically `f.particleMass`), resizes `f.staticGrid` when `tableSize < pts.len * 2`, and sets `f.staticGridDirty = true`.

## 4. Six Post-Slice-16 Scenes for `benchmarks/bench_suite.nim`

Add 6 runners to `benchmarks/bench_suite.nim` and wire them into `runAllForPrec[T]` (each supporting `f32` & `f64`, `--scene=<name>`, `--validate-hashes` determinism, and `--alloc-audit` `0.00` allocs/step):

1. `multiphysics_world_6way` — Slices 16–38 `MultiPhysicsWorld[T]` (rigid + soft + PBF fluid + thermal/rheology).
2. `cosserat_rods_world` — Slice 40 `PhysicsWorld[T]` + `CosseratRodSystem[T]`.
3. `public_api_queries_events` — Slice 41 handle getters, contact events, and `overlapAabb`/`overlapSphere`/`overlapPoint`.
4. `mls_mpm_continuum` — Slice 42 `PhysicsWorld[T]` + `MlsMpmSystem[T]` elastoplasticity.
5. `ccd_small_bullets` — Slice 43 small fast spheres (`r = 0.05 m, v = 60 m/s`) vs thin static walls with `ccdEnabled = true`.
6. `electromagnetics_world` — Slice 44 `PhysicsWorld[T]` + `EmSystem[T]` (dipoles + Biot–Savart coil + Reitz–Saslow plate braking).

## 5. Frozen Test Plan — `tests/test_slice45_external_validation.nim`

- **`S45-1` (`universal-curve-validation-nim` API, Edge Cases & Zero-Alloc):** `initReferenceCurve` sorting + duplicate/empty rejection, `evalCurve` interior/knot/clamping, asymmetric `validateAgainstCurve`, `estimateConvergenceOrder` (`p=1.0`, `p=2.0`, `R^2 > 0.9999`), and `0` allocs over 1,000 calls (`f64` & `f32`).
- **`S45-2` (SimBenchmark Bowling Ball & Rolling Circular Friction Cone):** End-to-end `PhysicsWorld[T].step()` analytical validation (`t_roll`, `v_roll`, `w_roll` within `< 0.5%`; circular friction cone within `< 0.5%`, `f64` & `f32`).
- **`S45-3` (SimBenchmark Elastic Bouncing & Multi-`dt` Convergence):** `m=10 kg, R=0.25 m, h0=2.0 m, e=1.0, mu=0` at `dt = 0.001 s` (`|dE/E0| < 1.0%`, zero energy gain) + convergence sweep `dt in [1/240, 1/500, 1/1000]` verified with `estimateConvergenceOrder`.
- **`S45-4` (External `scipy` `DOP853` Double Pendulum — Featherstone ABA & Maximal-Coordinate `PhysicsWorld`):**
  - Featherstone ABA RK4 matches `DOP853` (`rtol=1e-13, atol=1e-14`) to `< 1e-8 rad` at `t = 2.0 s`.
  - Maximal-coordinate `PhysicsWorld` hinge-joint double pendulum matches `DOP853` to `< 5e-3 rad` at `t = 2.0 s` (`dt=1/240, sub=4, hz=60`) and achieves `p ≈ 1.0` (`0.85 <= p <= 1.15`) when halving `dt` under `hz = 0`.
- **`S45-5` (External `scipy` `DOP853` Heavy Symmetric Lagrange Spinning Top):** `gmSplitting` conserves `|dLz| < 1e-9`, matches `DOP853` `e3(2.0 s)` within `< 5e-3` at `dt = 1/1000`, and outperforms `gmImplicitEuler` by `> 20×`.
- **`S45-6` (Martin & Moyce 1952 Dam Break & Hydrostatic Settling):** PBF `n^2 = 2` (`nx = 8, 12`) and `n^2 = 1` (`tankMax.x = 6.0 * a`) using `normalizeLatticeParticleMass` + `setUniformStaticBoundaries`, validated via `validateAgainstCurve` against the published Martin & Moyce experimental `ReferenceCurve` (band `[-0.05, +0.20]`), monotonic `H(T)` collapse, linear `step1 maxSpd ~ g*dt`, and quiescent hydrostatic closed-tank settling.
- **`S45-7` (Adversarial Parameter Sweep):** Multi-kernel (`fkWendlandC2`, `fkCubicSpline`, `fkPoly6Spiky`), multi-`supportScale` (`1.8, 2.1, 2.5`), multi-scale laboratory vs meter-scale PBF stability, and `f64`/`f32` parity.
- **`S45-8` (Build Slice 45 Verification Gate):**
  - `cartograph validate` + `cartograph checkin` for `universal-curve-validation-nim` v1.0.0.
  - `nimble test` (**46/46** suites PASS, including restored Gate 4 ledger `41/23/18`).
  - `nimble examples` (**7/7** PASS).
  - `nimble bench_allocs` (**`0.00`** allocs/step & hash determinism across all old + 6 new scenes).
  - `nimble verify_pkg` (**3/3** modes PASS: local, git-URL, develop, clean git status).
