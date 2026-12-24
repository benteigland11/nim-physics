# Note 177 — Slice 45 External Validation & Post-Slice-16 Benchmarks (Slot 0 Research)

- **Cycle:** 176 (Slot 0 of Build Slice 45 — Odd Hardening & Usability Track)
- **Backlog Item:** Hardening & Usability Backlog #4 — *External validation & up-to-date `benchmarks/`*
- **Date:** 2026-12-24

## 1. Objective & Scope

Hardening Backlog Item #4 addresses two long-standing credibility gaps in `nim-physics`:
1. **External Validation:** Validate core rigid-body, articulated/joint, and fluid scenes against **published experimental datasets** and **independent external reference solvers/benchmarks** (not merely internal self-consistency invariants).
2. **Up-to-Date `benchmarks/`:** `benchmarks/bench_suite.nim` currently has 16 scenes covering Slices 3–15 (`rigid_pyramid` through `pbf_morton_mixed_32k`). **Zero** post-Slice-16 systems (`MultiPhysicsWorld`, Cosserat rods, Slice 41 queries/events, MLS-MPM continuum, Slice 43 small-body CCD, Slice 44 electromagnetics) are benchmarked or audited for `0.00` steady-state allocations.

## 2. Literature & External Reference Benchmarks Surveyed

1. **Martin, J. C. & Moyce, W. J. (1952).** *"Part IV. An experimental study of the collapse of liquid columns on a rigid horizontal plane."* *Phil. Trans. R. Soc. Lond. A* 244(882), 312–324 (`doi:10.1098/rsta.1952.0006`).
   - Square-base (`n^2 = H_0/a = 1`) and tall-column (`n^2 = H_0/a = 2`, `a = 2.25 in = 0.05715 m`, `H_0 = 2a = 0.1143 m`) collapsing water column experiments measuring dimensionless surge front `Z(T) = x_front / a` and column height `H(T) = y_max / H_0` against `T = t * sqrt(n^2 * g / a)`.
   - At `n^2 = 2`: Martin & Moyce experimental front reaches `Z(2.0) ≈ 2.50–2.55` and `Z(3.0) ≈ 3.90`.
2. **Dominguez, J. M. et al. (2022) / DualSPHysics v5.4.0 Reference Case.** *"DualSPHysics: from fluid dynamics to multiphysics problems."* *Comput. Part. Mech.* 9, 867–895 (`doi:10.1007/s40571-021-00404-2`).
   - Published DimensionLab reference validation (`dualsphysics-martin-moyce`, 80 particles across `a = 0.05715 m`, DBC walls) reports DualSPHysics v5.4.0 leading Martin & Moyce (1952) by `+11.4% to +16.1%` across `T = 1.0..3.0` (accepted validation band `-5% to +20%`; physical lag in the 1952 experiment arises from finite waxed-paper diaphragm lift time and wall/bed friction).
3. **Hwangbo, J., Lee, J. & Hutter, M. (2018) — SimBenchmark (ETH Zurich RSL).** *Physics engine benchmark for robotics applications: RaiSim vs. Bullet vs. ODE vs. MuJoCo vs. DartSim* (`https://leggedrobotics.github.io/SimBenchmark/`).
   - **Rolling Test (isotropic vs. pyramid friction cone):** 10 kg box on static ground (`mu_bg = 0.4`), 25 × 1 kg solid spheres on box (`mu_bb = 0.8`), 150 N diagonal (45°) horizontal force, `dt = 0.001 s`, `g = 9.81 m/s^2`.
     - Analytical circular-cone solution: `f_g = 0.4 * 35 * 9.81 = 137.34 N < 150 N`; each rolling sphere satisfies `a_ball = (2/7) a_box`, `f_ball = (2/7) m_b a_box = 0.211 N << 7.848 N`, yielding `a_box = (150 - 137.34) / (10 + 25 * 2/7) = 0.738500 m/s^2`, `a_ball = 0.211000 m/s^2`.
     - Pyramid-cone solvers (ODE, DART) fail to move at 45° because `sqrt(2) * 137.34 = 194.23 N > 150 N`.
   - **Elastic Bouncing Test:** 7 × 7 = 49 spheres (10 kg each), `e = 1.0`, `mu = 0.0`, free drop onto static ground; metric is mechanical energy conservation.
4. **Horak, P. C. & Trinkle, J. C. (2019).** *"On the Similarities and Differences Among Contact Models in Robot Simulation."* *IEEE RA-L* 4(2), 493–500; and **Acosta, B., Yang, W. & Posa, M. (2022).** *"Validating Robotics Simulators on Real World Impacts."* `arXiv:2110.00541`.
5. **Independent High-Order ODE Reference (`scipy.integrate.solve_ivp`, `DOP853`, `rtol=1e-13, atol=1e-14`):**
   - Exact nonlinear Euler–Lagrange 2-link double pendulum (`m1=m2=1 kg, L1=L2=1 m, g=9.81 m/s^2, th1=th2=pi/2`, chaotic regime, verified `E(t) = 0.000000000000` to 12 decimal places).

## 3. Live Empirical Slot 0 Probes Against `nim-physics` (`float64`, `-d:release --mm:arc`)

| Benchmark | External Reference | `nim-physics` Measured | Relative Error / Status |
|---|---|---|---|
| **Bowling Ball Sliding-to-Rolling** (`v0=6 m/s, R=0.108 m, mu=0.2, dt=1/240`) | Exact: `v_f = 4.285714 m/s`, `w_f = 39.682540 rad/s` | `vx = 4.282671`, `wz = 39.705112` | **0.0710% / 0.0569% PASS** |
| **SimBenchmark Rolling Test** (10 kg box + 25×1 kg balls, 150 N @ 45°, `dt=0.001`) | Exact circular cone: `v_box(1s) = 0.738500`, `v_ball(1s) = 0.211000` | `v_box = 0.739569`, `v_ball_avg = 0.211560` | **0.145% / 0.265% PASS** (confirms isotropic 2D disk cone in `solver.nim`) |
| **SimBenchmark Elastic Bouncing** (7×7 10 kg balls, `e=1.0, mu=0, dt=1/240, 2s`) | Exact: `E = 9613.8000 J` (constant) | `E_end = 9450.4591 J` | **1.699% energy loss** (zero blow-up; diagnose `restitutionThreshold` / soft-contact bias in Slot 1) |
| **Double Pendulum (`Featherstone ABA RK4`, `dt=0.001`)** | `scipy` `DOP853` (`rtol=1e-13`): `t=2.0s: th1=-0.482971534, th2=-1.324048712` | `t=2.0s: th1=-0.482971534, th2=-1.324048712` | **9/9 digits identical (`< 1e-9 rad`) PASS** |
| **Martin & Moyce (1952) Dam Break (baseline PBF, `a=0.05715 m, sp=0.00714 m, dt=0.001`)** | Exp (`n^2=2`): `Z(2.0)≈2.55, Z(3.0)≈3.90`, `H(T) < 1` monotonically | `Z(2.0)=5.206, H(2.0)=2.323`, `step1 maxSpd=1.91 m/s` | **FAIL — REAL BUG DISCOVERED** (see §4) |

## 4. Critical Discovery: PBF `t=0` Lattice Over-Density & Multi-Layer Akinci Psi Velocity Cannon

Testing `PbfFluidSystem` at Martin & Moyce's real laboratory scale (`a = 0.05715 m`, `sp = 7.14 mm`, `dt = 0.001 s`) exposed a genuine scale/timestep bug invisible in prior `sp = 0.05 m, dt = 1/60 s` unit tests:

- **Symptom:** Shrinking `dt` from `0.01 s` to `0.001 s` at `sp = 0.05 m` increased step-1 `maxSpd` by **10×** (`1.5176 m/s -> 14.3100 m/s`)! At `sp = 0.00714 m, dt = 0.001 s`, step-1 `maxSpd = 1.9099 m/s` (195× `g*dt`), blowing the water column upward to `H = 2.61 * H_0`.
- **Two Compounding Root Causes:**
  1. **Discrete 3D Cubic Lattice Over-Density:** On a uniform cubic lattice (`addFluidBox`), the discrete Wendland C2 sum `sp^3 * sum_k W(|k|*sp, h)` exceeds `1.0`:
     - `supportScale = 1.80 -> 1.065562`, `2.00 -> 1.033843`, `2.10 -> 1.028097`, `2.25 -> 1.022972`, `2.50 -> 1.013365`.
     - Thus even an infinite bulk cubic lattice starts at `+2.81%` over-density (`C_i = +0.0281`), causing a fixed `O(sp)` geometric pushout on substep 1 that PBF converts to an `O(sp / subDt)` launch velocity!
  2. **Multi-Layer Akinci `Psi_b` Over-Weighting:** `sampleTankBoundary(..., layers = 2)` builds a 2-layer wall, then `computeAkinciPsi` computes `Psi_b = rho_0 / sum_{l in N_b} W_bl`. Because boundary particles lack neighbors on the fluid side, `staticBoundaryPsi / m_fluid` averages `1.140×` (up to `1.551×`), double-counting the wall mass on top of the 2nd layer.
- **Verified Fix (Prototype Probe):**
  - Normalizing `particleMass = (restDensity * sp^3) / latticeSum(supportScale)` AND using uniform-volume multi-layer static tank `staticBoundaryPsi[i] = mNorm` (opt-in config/helper so all existing Slice 14–38 hash tests remain 100% bit-exact!):
    - Step-1 `maxSpd` drops **148×**: `1.9099 m/s -> 0.012906 m/s` (`g * dt = 0.009810 m/s`).
    - **Martin & Moyce (1952) `n^2 = 2` (`8×16×4`, `sp = 7.14 mm, dt = 0.001 s`):**
      - `T = 1.001`: `Z = 1.489`, `H = 0.898`
      - `T = 1.501`: `Z = 1.946`, `H = 0.807`
      - `T = 2.001`: `Z = 2.535` (Exp `2.50–2.55`), `H = 0.699`
      - `T = 2.501`: `Z = 3.233`, `H = 0.597`
      - `T = 3.002`: `Z = 3.992` (Exp `3.90`), `H = 0.503`

## 5. Audit of `benchmarks/bench_suite.nim` Post-Slice-16 Gaps

`benchmarks/bench_suite.nim` currently stops at Slice 15 (`pbf_morton_mixed_32k`). For Slice 45, we will add **6 post-Slice-16 scenes** (each supporting `f32` & `f64`, `--validate-hashes` determinism, and `--alloc-audit` `0.00` allocs/step):
1. `multiphysics_world_6way` — Slices 16–38 `MultiPhysicsWorld[T]` (rigid + soft + PBF fluid + thermal/rheology).
2. `cosserat_rods_world` — Slice 40 `PhysicsWorld[T]` + `CosseratRodSystem[T]` coupled rod chain.
3. `public_api_queries_events` — Slice 41 `PhysicsWorld[T]` contact events + `overlapAabb`/`overlapSphere`/`overlapPoint` hot-path benchmark.
4. `mls_mpm_continuum` — Slice 42 `PhysicsWorld[T]` + `MlsMpmSystem[T]` (Neo-Hookean elastic & Drucker–Prager granular).
5. `ccd_small_bullets` — Slice 43 `PhysicsWorld[T]` high-speed small spheres (`r = 0.05 m, v = 60 m/s`) vs. thin static walls with `enableCcd = true`.
6. `electromagnetics_world` — Slice 44 `PhysicsWorld[T]` + `EmSystem[T]` (dipoles + Biot–Savart coil + Reitz–Saslow eddy-current plate braking).

## 6. Cartograph Registry Audit & Extraction Plan

- Searched `.cartograph/library/` (45 widgets scanned) and `.cartograph/departments/` (`woodworking` only):
  - **Reuse:** `universal-bench-stats-nim` (already live-imported in `benchmarks/bench_harness.nim`).
  - **Gap confirmed:** No curve-validation / experimental-dataset comparison / Richardson convergence widget exists in `.cartograph/library/`.
  - **Slice 45 Extraction Candidate:** `universal-curve-validation-nim` v1.0.0 — zero-dependency, generic `T: SomeFloat` library providing `DataPoint[T]`, `ReferenceCurve[T]`, piecewise-linear `evalCurve`, `CurveErrorMetrics[T]` (`l1`, `l2`/RMSE, `linf`, `maxRelErr`, `meanSignedBias`, `inBandCount`), asymmetric-band `validateAgainstCurve`, and log-log `estimateConvergenceOrder`. Will be live-imported by `tests/test_slice45_external_validation.nim` (and optional `src/` helper if exposed, respecting Gate 4 zero-shadow-duplication invariant).

## 7. Next Steps (Cycle 177 — Slot 1)

1. Verify complete Martin & Moyce (1952) `n^2 = 1` and `n^2 = 2` experimental tables (`Z(T)` & `H(T)`) and run a PBF resolution-convergence sweep (`nx = 8, 12, 16`) plus hydrostatic pressure `P = rho * g * h` and Archimedes buoyancy equilibrium checks.
2. Diagnose the `1.699%` energy loss in SimBenchmark Elastic Bouncing (`restitutionThreshold` vs. soft-contact bias vs. `dt`) and check whether a clean opt-in or fix improves elastic energy conservation without regressing stacking.
3. Cross-validate **maximal-coordinate `PhysicsWorld` revolute joints** (double pendulum) AND **heavy symmetric Lagrange spinning top** (implicit gyroscopic Euler vs. McLachlan Lie–Poisson) against `scipy` `DOP853`.
4. Prototype all 6 post-Slice-16 `bench_suite.nim` scenes in `/tmp` and verify `0.00` allocs/step + bit-exact determinism.
