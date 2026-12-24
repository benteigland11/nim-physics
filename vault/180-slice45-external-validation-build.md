# Build Slice 45 — External Validation, Curve-Validation Widget, PBF Lattice Helpers & Post-Slice-16 Benchmarks

- **Cycle:** 179 (Slot 3 — Build Wake, Odd Hardening & Usability Track)
- **Backlog Item:** Hardening & Usability Backlog #4 — *External validation & up-to-date `benchmarks/`* (**DONE**)
- **Date:** 2026-12-24
- **Preceding Research Notes:** `177-slice45-external-validation-and-benchmarks.md`, `178-slice45-validation-probes-and-bench-prototypes.md`, `179-slice45-preflight-spec-freeze.md`

## 1. Summary of Changes

### 1.1 Cartograph Widget Extracted, Validated & Checked In
- **NEW `universal-curve-validation-nim` v1.0.0** (`cg/universal_curve_validation_nim/`, checked into `.cartograph/library/universal/universal-curve-validation-nim/`):
  - Pure-Nim, zero-dependency generic `T: SomeFloat` (`float32`/`float64`) curve-validation and Richardson convergence library (214 LOC `src/curve_validation_lib.nim`, 93 LOC `tests/test_curve_validation.nim`, runnable offline example in `examples/`).
  - Public API: `DataPoint[T]`, `ReferenceCurve[T]`, `CurveErrorMetrics[T]`, `ConvergenceFit[T]`, `initReferenceCurve`, `evalCurve` (O(log M) binary-search piecewise-linear interpolation with endpoint clamping, zero allocs), `validateAgainstCurve` (asymmetric relative tolerance band, denominator floor, zero allocs), and `estimateConvergenceOrder` (OLS log-log slope `p` and `R^2`, zero allocs).
  - Validated with `cartograph validate cg/universal_curve_validation_nim` (`"Widget is valid"`) and live-imported via thin wrapper `src/nim_physics/validation.nim` (6 LOC, re-exported from `src/nim_physics.nim`) with zero shadow duplication.
- **Gate 4 Restoration (`tests/test_slice39_packaging_and_dedup.nim`, +43/-3 LOC):**
  - Restored the Gate 4 assertions accidentally truncated in Slice 42 (`81bef51`) and updated the ledger to **41 total `cg/` widgets = 22 active `src/` + 1 bench (`universal_bench_stats_nim`) = 23 live-imported, 18 deferred**, adding `universal_mls_mpm3d_nim`, `universal_electromagnetics3d_nim`, and `universal_curve_validation_nim`.

### 1.2 Opt-In PBF Lattice-Normalization & Uniform-Volume Boundary Helpers (`src/nim_physics/fluid/pbf_solver.nim`, +47 LOC)
- Added `computeCubicLatticeKernelSum[T]`, `normalizeLatticeParticleMass[T]`, and `setUniformStaticBoundaries[T]`.
- Strictly opt-in: default `initPbfFluid` and all Slice 14–38 bit-exact hashes remain unchanged.
- Verified dimensionless lattice kernel sums at `supportScale = 2.1`:
  - `fkWendlandC2`: `1.028097` (`f64` & `f32`)
  - `fkCubicSpline`: `1.002863` (`f64` & `f32`)
  - `fkPoly6Spiky`: `1.014802` (`f64`) / `1.014801` (`f32`)

### 1.3 Six Post-Slice-16 Benchmark Scenes (`benchmarks/bench_suite.nim`, +449 LOC)
Added 6 release/alloc/hash-verified scenes wired into `runAllForPrec[T]` (both `f32` & `f64`):

| Scene (`T=1`, `-d:release --mm:arc`) | Prec | Med (ms) | p95 (ms) | Steps/s | Allocs/step (`bench_allocs`) | Release Hash |
| --- | :---: | ---: | ---: | ---: | ---: | --- |
| `multiphysics_world_6way` | f32 | 0.3656 | 0.4443 | 2735.1 | 0.00 | `6B711DF2C3531030` |
| `multiphysics_world_6way` | f64 | 0.4853 | 0.5795 | 2060.5 | 0.00 | `7A2F648FC28F32A4` |
| `cosserat_rods_world` | f32 | 1.2404 | 1.2594 | 806.2 | 0.00 | `D18E2C2B00E3E604` |
| `cosserat_rods_world` | f64 | 1.4344 | 1.4549 | 697.2 | 0.00 | `584FB62BDB17538C` |
| `public_api_queries_events` | f32 | 0.1716 | 0.1780 | 5828.1 | 0.00 | `9E00001A4518B356` |
| `public_api_queries_events` | f64 | 0.2963 | 0.3131 | 3375.2 | 0.00 | `78D212213545C4D1` |
| `mls_mpm_continuum` | f32 | 1.7530 | 1.8581 | 570.4 | 0.00 | `876C23F9351BD8B0` |
| `mls_mpm_continuum` | f64 | 1.9439 | 2.6233 | 514.4 | 0.00 | `0BA661E77F2DF86C` |
| `ccd_small_bullets` | f32 | 0.1511 | 0.4426 | 6619.1 | 0.00 | `7CA72A1D9E94A616` |
| `ccd_small_bullets` | f64 | 0.1290 | 0.3753 | 7754.4 | 0.00 | `FFC4AAC70074B5BF` |
| `electromagnetics_world` | f32 | 0.0282 | 0.0354 | 35472.9 | 0.00 | `B632E3B0D34C8423` |
| `electromagnetics_world` | f64 | 0.0343 | 0.0437 | 29115.9 | 0.00 | `3BA8CAF0F6890FAA` |

### 1.4 External Validation & Adversarial Test Suite (`tests/test_slice45_external_validation.nim`, 615 LOC)
Measured results across `float64` and `float32` (`-d:release --mm:arc`):
- **S45-1 (`universal-curve-validation-nim`):** Sorting, duplicate/empty rejection, clamping, asymmetric bands, exact OLS convergence recovery, and `0` allocs over 1,000 calls.
- **S45-2 (SimBenchmark Bowling Ball & Circular Friction Cone):**
  - Bowling ball: `tRoll = 0.8750 s` (err `0.144%`), `v = 4.2827 m/s` (err `0.071%`), `w = 39.7049 rad/s` (err `0.056%` f64 / `0.057%` f32).
  - Rolling circular friction cone: `vBox = 0.73891` (err `0.056%` f64 / `0.093%` f32), `vBall = 0.21173` (err `0.345%` f64 / `0.384%` f32).
- **S45-3 (SimBenchmark Elastic Bouncing & Multi-`dt` Convergence):**
  - `dt = 0.001 s`: `Ef = 195.238 J` vs `E0 = 196.200 J` (`dE/E0 = -0.490%` f64 / `-0.427%` f32, zero energy gain).
  - Multi-`dt` sweep: `p = 0.998` (`R^2 = 1.00000`) f64 / `p = 0.997` (`R^2 = 1.00000`) f32.
- **S45-4 (External `scipy` `DOP853` Double Pendulum):**
  - Featherstone ABA RK4 at `t = 2.0 s`: `err1 = 3.016e-10 rad, err2 = 2.608e-10 rad` (f64); `1.729e-6 / 2.027e-6 rad` (f32).
  - Maximal-coordinate `PhysicsWorld` (`dt = 1/240, hz = 60`): `err1 = 5.326e-4 rad, err2 = 2.514e-3 rad` (f64); `hz = 0` convergence `p = 0.969, R^2 = 0.99996` (f64) / `p = 0.970, R^2 = 0.99991` (f32).
- **S45-5 (External `scipy` `DOP853` Heavy Symmetric Lagrange Spinning Top):**
  - `gmSplitting` at `dt = 1/1000`: `|de3| = 4.272e-3, |dLz| = 2.509e-14` (f64) vs `gmImplicitEuler` `|de3| = 1.173e-1` (**`27.5×`** more accurate in f64, **`29.0×`** in f32).
- **S45-6 (Martin & Moyce 1952 Dam Break & Hydrostatic Settling):**
  - `n^2 = 2, nx = 8`: `inBand = 5/5`, signed rel error `[-3.22%, +0.85%]`, `step1MaxSpd = 0.01251 m/s`.
  - `n^2 = 2, nx = 12`: `inBand = 5/5`, signed rel error `[-0.70%, +3.10%]` (f64) / `[-0.70%, +3.11%]` (f32), `step1MaxSpd = 0.01266 m/s`.
  - `n^2 = 1, nx = 8`: `Z(3.0) = 5.215, H(3.0) = 0.324`.
  - Hydrostatic `8x12x8` (1.0 s): `maxSpd = 0.1685 m/s` (f64) / `0.2085 m/s` (f32), `yMax = 0.5578 m` vs `0.600 m`.
- **S45-7 (Adversarial Sweep):** Multi-kernel (`fkWendlandC2`, `fkCubicSpline`, `fkPoly6Spiky`), multi-`supportScale` (`1.8, 2.1, 2.5`), laboratory vs meter-scale PBF stability, and `f64`/`f32` parity.

## 2. Full Verification Gate Results
- `cartograph validate cg/universal_curve_validation_nim`: **PASS** (`Widget is valid`), checked into `.cartograph/library/universal/universal-curve-validation-nim/`.
- `nimble test`: **46/46 suites PASS** (`684 [OK]`, `0 [FAILED]`), including restored Gate 4 ledger (`41 total = 22 active src/ + 1 bench + 18 deferred`).
- `nimble examples`: **7/7 PASS**.
- `nimble bench_allocs`: **158/158 rows `0.00` Allocs/step**, deterministic hashes verified.
- `nimble verify_pkg`: **3/3 modes PASS** (`local`, `git-url`, `develop`, git status unchanged).

## 3. Next Focus
- **Cycle 180 (Slot 0 — Build Slice 46, Even Creative Physics Exploration Track):** All 4 initial Hardening & Usability Backlog items are now complete; select the next ambitious 3D creative physics capability (e.g., granular/fracture/aerodynamics/acoustic-raytracing/differentiable physics) while continuing to alternate with odd hardening slices (e.g., draining the 18 deferred Cartograph shadow widgets).
