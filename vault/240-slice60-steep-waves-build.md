# 240 — Build Slice 60: Nonlinear Steep Waves (Stokes-5 & Gerstner) — Cycle 239 (Slot 3, Even Creative Track)

Spec: Note 239 (`vault/239-slice60-steep-waves-spec-freeze.md`). Research: Notes 237–238.

## What Was Built
1. **Cartograph Widget `universal-steep-waves-nim` v1.0.0** (`cg/universal_steep_waves_nim`, validated & checked in to local library; live-imported from `src/nim_physics/fields/marine.nim`, zero duplicate copies):
   - Searched `.cartograph/library` (`widget.json` files) for `wave|stokes|gerstner|marine|ocean|sea`: found `universal-marine-hydro3d-nim`, `universal-marine-propulsion3d-nim`, and `universal-mooring-cable3d-nim`, none of which contain nonlinear steep-wave kernels. Created `universal-steep-waves-nim` v1.0.0.
   - **Fenton (1985) Stokes-5:** `stokesCoefficients` (Table 1, attributed, cross-checked against `raschii` 2.0.0 Apache-2.0) with overflow-safe scaled potential weights `as_ij = A_ij * 0.5 * exp(j*kd)` so `float32` and `float64` never overflow at arbitrarily large `k*d` (including non-vanishing deep-water `A42` and `A53` harmonics). `initStokes5FromLength` / `initStokes5FromPeriod` (damped Newton on `k*c(k) = 2*pi/T`, supporting Stokes' 1st `scEulerian` and 2nd `scMassTransport` current definitions with `u2 = c - Q/d`), `stokesEta`, `stokesEtaSlope`, `stokesPhi`, `stokesVel`, `stokesAccel` (analytic `-c * d/dx`), and `stokesPressureDyn` (unsteady Bernoulli with `R` fixed on the free surface at init).
   - **Exact Deep-Water Gerstner (1802; Constantin 2001):** `initGerstner` / `initGerstnerFromPeriod`, `gerstnerPos`, `gerstnerLabelVelAcc`, damped 2D Newton `gerstnerInvert` (step clamped to `0.25/k`, `b <= 0`), `gerstnerSurfaceLabel`, `gerstnerEta`, `gerstnerEtaAndSlope`, `gerstnerPressure` (`p/rho = -g*b + (g*k/2)*(r^2 - rs^2)`), `gerstnerPressureDyn` (`rho*g*(r*cos(th) + 0.5*k*r^2)`), and `gerstnerKinematics`.
   - **Validity:** `steepValidity(H, L, d)` checking Miche breaking limit `H/L <= 0.142*tanh(kd)` and `L <= 10*d` for Stokes-5, and `k*rs < 1` for Gerstner.

2. **Engine Integration (`src/nim_physics/fields/marine.nim`, `src/nim_physics/dynamics/world.nim`):**
   - Added `SteepWaveKind` (`swNone`, `swStokes5`, `swGerstner`) and `SteepWave[T]` to `MarineSystem[T]` (default `swNone`).
   - Added `setStokes5Wave`, `setGerstnerWave`, `clearSteepWave`, `hasWaves`, `evalSeaSurface`, `evalSeaKinematics`, and `computeSeaFroudeKrylovWrench` (Dunavant 7-point quadrature over `evalSeaKinematics`).
   - Fast-path return when `sys.steep.kind == swNone` guarantees **bit-identical** output and identical `hashMarineSystem` to Slices 54/56/58.
   - Switched all 3 `world.nim` call sites (mooring sampling, marine surface/FK panel clipping, Morison/diffraction kinematics) + `hasWaves()` guards.

3. **NPHY v2 Snapshot Chunk `WAVE` (`src/nim_physics/dynamics/snapshot.nim`):**
   - Added `ssSteepWave` (mask bit 4, chunk rank 13, `NumChunkRanks = 14`, `SubsystemMaskBits = 0b11111'u32`).
   - Carries kind, direction, phase, H, T, L, k, c/omega, d/waterY, g, yBar, current definition and value; recomputes Fenton coefficients and Bernoulli constant `R` on load (bitwise identical).
   - `MARN` unchanged; legacy Slice 57/58 snapshots without `WAVE` load cleanly with `swNone`.
   - Updated `tests/test_slice57_snapshot_subsystems.nim` S57-3c unknown-bit check from bit 4 (`16`) to bit 5 (`32`), matching Slice 58's precedent when bit 3 was assigned to `PROP`.

4. **Tests, Example, Benchmark & Ledger:**
   - `tests/test_slice60_steep_waves.nim` (11 `[OK]` tests covering S60-1..S60-9).
   - `examples/steep_wave_tracer_drift.nim` (prints measured Stokes-5 vs Gerstner tracer drift ratios).
   - `benchmarks/bench_suite.nim`: added `steep_waves_eval` scene (eval throughput ms per 1e6 points for linear, Stokes-5, Gerstner in f32 and f64).
   - `tests/test_slice39_packaging_and_dedup.nim` Gate 4 ledger updated `50 -> 51` (`49 active src/ + 1 bench + 1 tools = 51/51 = 100.0%`, `0 deferred`).
   - `tests/expected_ok.tsv` updated with `test_slice60_steep_waves\t11`.

## Measured Gate Results (actual runs)
- **S60-1 (Airy limit, `eps = 0.02 -> 0.01 -> 0.005`):** min convergence orders `eta = 2.02`, `u = 2.04`, `c = 2.00` (gate `>= 1.9`).
- **S60-2 (BC residuals, 256 pts, `kd in {0.8, 1.5, 3, 10}`, `eps = 0.1 -> 0.05 -> 0.025`):** min observed orders `kin = 5.95`, `bern = 6.00` (gate `>= 5.7`).
- **S60-3 (Field equations):** FD Laplacian convergence order `2.00` (gate `>= 1.8`), `max|w_bed| = 0.00e+00` (gate `<= 1e-12`).
- **S60-4 (Deep-water dispersion at `kd = 10`):** PASS within `O(eps^2)`.
- **S60-5 (Crest asymmetry & height):** `eta(crest) - eta(trough) = H` to `<= 1e-9*H` and `crest - d > H/2` for `eps >= 0.05` — PASS.
- **S60-6 (External `raschii` 2.0.0 7-row fixture):** max relative error `f64 = 3.93e-15` (gate `<= 1e-10`), `f32 = 1.41e-06` (gate `<= 1e-4`).
- **S60-7 (Gerstner exactness, `k*rs in {0.157, 0.446, 0.95}`):** dyn BC `<= 1e-12`, Jacobian `<= 1e-12`, 100T orbit `<= 1e-9`, mean `eta <= 1e-10*H`, damped inversion `<= 1e-9` in `<= 12` iters, label-space pressure gradient FD match `< 1e-6` — PASS.
- **S60-8 (End-to-end `step()`):**
  - Submerged neutrally buoyant Morison tracer (`H = 2.5 m, T = 7.0 s, z0 = -5.0 m, r = 0.25 m, cdLin = 20, dt = 1/120 s`, 20 periods):
    - Theoretical `U_s(yMean) = 0.06631 m/s`
    - **Stokes-5** mean +x drift = `0.06676 m/s` (**100.7%** of `U_s`, gate within 30%)
    - **Gerstner** mean +x drift = `-0.00149 m/s` (**2.3%** of `U_s`, gate `<= 15%`)
  - Floating box heave & FK wrench at `eps = 0.01`: `heaveRel = 0.255%`, `fkRel = 0.515%` vs linear Airy (gate `<= 2%`).
  - Serial == `stepParallel` T1/T4/T8 hashes identical for both Stokes-5 and Gerstner; `f32` & `f64` pass; `WAVE` snapshot 200-step continuation bit-identical with bitwise-equal recomputed coefficients; legacy `MARN`-only snapshot restores with `swNone`.
  - Existing Slice 54/56/57/58 tests pass with unchanged hashes under `swNone`.
- **S60-9 (Adversarial sweep):** `kd in [0.5, 30]`, `eps in [0.001, 0.95*limit]`, unnormalized & `(0,0)` directions, `H = 0`, `T = 1e4 s`, out-of-range raise / `allowOutOfRange` finite, air cutoff (`vel = 0`), deep decay, Gerstner cusp-adjacent `k*rs = 0.99` — zero NaN/Inf.

## Eval Throughput Benchmark (`-d:release --mm:arc`, ms per 1e6 evaluations)
| Kernel | f32 Med (ms / 1M) | f32 Mpts/s | f64 Med (ms / 1M) | f64 Mpts/s |
|---|---:|---:|---:|---:|
| Linear Airy (1 comp) | 84.17 | 11.9 | 111.89 | 8.9 |
| Stokes-5 (Fenton 1985) | 223.11 | 4.5 | 425.29 | 2.4 |
| Gerstner (damped 2D Newton) | 180.53 | 5.5 | 335.73 | 3.0 |

## Full Verification
- `nimble test` (parallel runner): **61/61 files PASS, 898 `[OK]`, 0 failures**, wall time **482.0 s**.
- `nimble verify_pkg`: **ALL 3 MODES PASSED** (local, git-url, develop).
- `cartograph validate cg/universal_steep_waves_nim`: **PASS**; `cartograph checkin`: **registered v1.0.0**.

## New Open Questions
- **OQ-S60-1:** Multi-component nonlinear wave interaction (second-order irregular wave sum/difference frequencies or Fenton stream-function solver for shallow water `L > 10*d`).
- **OQ-S60-2:** Analytic/implicit drag or full Froude-Krylov pressure-gradient coupling on submerged spheres so finite-inertia neutrally buoyant tracers have zero secular vertical drift even at large `dt` and lower `cdLin`.
