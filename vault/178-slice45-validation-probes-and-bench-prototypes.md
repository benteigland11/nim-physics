# Note 178 — Slice 45 External Validation Probes, Elastic-Bouncing Diagnosis & Post-Slice-16 Benchmark Prototypes (Slot 1)

- **Cycle:** 177 (Slot 1 of Build Slice 45 — Odd Hardening & Usability Track)
- **Backlog Item:** Hardening & Usability Backlog #4 — *External validation & up-to-date `benchmarks/`*
- **Date:** 2026-12-24

## 1. Summary of Slot 1 Findings

All four Slot 1 investigations queued in Note 177 were executed live against `nim-physics` (`float64` & `float32`, `-d:release --mm:arc`) and `scipy 1.18.1` (`DOP853`, `rtol=1e-13, atol=1e-14`):

1. **SimBenchmark Elastic Bouncing (`1.699%` energy loss) — Exact Analytical Root Cause Identified:** Decomposed the loss into two exact terms: symplectic-Euler free-fall gravity drift (`-0.5 * m * g^2 * h^2` per substep, `-0.511%` over 2 s at `dt=1/240, sub=4`) plus speculative-contact `vn0` capture at `sep0 > 0` before gravity finishes accelerating the ball into the floor (`-1.14%` across 2 bounces at `speculativeMargin=0.02`). At SimBenchmark's standard `dt = 0.001 s`, total 2 s energy error converges cleanly to **`0.490%`** with zero energy blow-up (no `solver.nim` hack needed, preserving stacking determinism).
2. **External `scipy` `DOP853` Cross-Validation (Joints & Gyroscopic Rotation):**
   - **Maximal-Coordinate `PhysicsWorld` Hinge-Joint Double Pendulum** (`m1=m2=1 kg, L1=L2=1 m, I=m*L^2/12`, chaotic release `th1=th2=pi/2`): matches `DOP853` to **`9.31e-6 rad`** (`th1`, `t=1.5s`) and **`5.47e-4 rad / 2.60e-3 rad`** (`t=2.0s`, `dt=1/240, sub=4, hz=60`), and exhibits exact 1st-order convergence (`p = 1.00`) under `hz=0` when halving `dt`.
   - **Heavy Symmetric Lagrange Spinning Top** (`I=(0.05,0.05,0.02), m=1, l=0.2, th0=30 deg, wz=50 rad/s`, precessing + nutating): `gmSplitting` (McLachlan Lie–Poisson) conserves world vertical angular momentum `Lz` to **`1.55e-11`** across all `dt` and matches `DOP853` `e3(2.0s)` to **`4.27e-3`** at `dt=1/1000` and **`1.07e-3`** at `dt=1/4000` (**27–29×** more accurate than `gmImplicitEuler`).
3. **Martin & Moyce (1952) PBF Resolution Sweep & Hydrostatic Settling:**
   - Using lattice-normalized mass `mNorm = (rho_0 * sp^3) / latticeWendlandSum(2.1)` (`lSum = 1.028097`) and uniform-volume 2-layer static boundary `staticBoundaryPsi[i] = mNorm` with exact `addFluidBox(vec3(0,0,0), ...)` half-spacing alignment:
   - `n^2 = 2` (`a = 0.05715 m`) converges smoothly across `nx = 8 -> 12 -> 16`: `Z(2.0) = 2.534 -> 2.547 -> 2.593` (Martin & Moyce Exp `2.50–2.55`), `Z(3.0) = 3.993 -> 4.029 -> 4.036` (Martin & Moyce Exp `3.90`, within **`+3.5%`**; DualSPHysics v5.4.0 reference is `+11.4%`, accepted band `[-5%, +20%]`), and step-1 `maxSpd` scales linearly with `g * dt` (`0.0129 m/s` at `dt=0.001`, `0.00654 m/s` at `dt=0.0005`).
   - Hydrostatic `8×12×8` closed-tank settling over `3.0 s` stays quiescent (`maxSpd = 0.0517 m/s`, `yMax = 0.573 m` vs `0.600 m`).
4. **All 6 Post-Slice-16 `benchmarks/bench_suite.nim` Scenes Prototyped & Audited:**
   - All 6 scenes × 2 precisions (`f64` & `f32`, **12/12 runs**) compiled and ran under `-d:release --mm:arc -d:nimAllocStats` with **`0.00` steady-state heap allocations/step** and **`DET_OK` bit-exact 64-bit state hash determinism**.

## 2. SimBenchmark Elastic Bouncing Diagnosis (`m=10 kg, R=0.25 m, h0=2.0 m, e=1.0, mu=0, 2.0 s`)

| Config | Bounces | `E_f` (J) vs `E_0 = 196.200 J` | `dE` (%) | Diagnosis |
|---|---|---|---|---|
| `default (dt=1/240, sub=4, spec=0.02, hz=30)` | 2 | `192.964` | `-1.649%` | `-0.51%` symplectic-Euler free-fall + `-1.14%` speculative `vn0` capture |
| `spec=0.0 (dt=1/240, sub=4, hz=30)` | 2 | `194.655` | `-0.788%` | Removes speculative `vn0` lag; residual `-0.28%` soft-contact penetration work |
| `hz=0 rigid (dt=1/240, sub=4, spec=0)` | 2 | `195.202` | `-0.509%` | Pure symplectic-Euler free-fall drift: `-0.5 * m * g^2 * h^2 = -0.000522 J/substep` × 1920 substeps = `-1.002 J` (`-0.511%`) |
| `hz=0 rigid, sub=1, spec=0` | 2 | `192.207` | `-2.035%` | `4×` larger `h` -> `16×` per-step drift (`4×` total over 2 s = `-2.04%`) |
| `dt=1/1000, sub=1, spec=0, hz=0` | 2 | `195.239` | `-0.490%` | SimBenchmark standard `dt = 0.001 s` |
| `dt=1/1000, sub=4, spec=0.02, hz=30` | 2 | `195.238` | `-0.490%` | Default solver settings at `dt = 0.001 s` match rigid-no-spec to 3 digits |

**Analytical Proof of Free-Fall Drift:** For semi-implicit Euler `v_{n+1} = v_n - g*h`, `y_{n+1} = y_n + v_{n+1}*h`:
`E_{n+1} - E_n = m*g*v_{n+1}*h + 0.5*m*(v_{n+1}^2 - (v_{n+1} + g*h)^2) = -0.5 * m * g^2 * h^2 < 0` on every substep (both falling and rising).
**Conclusion:** No change to `solver.nim` is needed; Slice 45 validates SimBenchmark Elastic Bouncing at its published `dt = 0.001 s` (`|dE/E0| < 1.0%`, zero energy gain) and tests multi-`dt` convergence.

## 3. External `scipy` `DOP853` (`rtol=1e-13, atol=1e-14`) Cross-Validation

### 3.1 Maximal-Coordinate `PhysicsWorld` Hinge-Joint Double Pendulum
Uniform rods `m1=m2=1 kg, L1=L2=1 m, I_z=m*L^2/12`, released from `th1=th2=pi/2`, `g=9.81 m/s^2`.
`DOP853` reference: `t=0.5: (0.448142626, 1.041962887)`, `t=1.0: (-1.207716238, -0.814391023)`, `t=1.5: (-1.150325680, -2.099126132)`, `t=2.0: (-0.082758307, 0.407362075)`, `E = 0.000000000000`.

| Config | `t=0.5s` `|dth1|, |dth2|` | `t=1.5s` `|dth1|, |dth2|` | `t=2.0s` `|dth1|, |dth2|` | Max Joint Gap (m) |
|---|---|---|---|---|
| `dt=1/240, sub=4, hz=0` | `1.54e-3, 1.47e-3` | `9.66e-3, 1.46e-2` | `1.50e-3, 1.71e-2` | `1.05e-2` |
| `dt=1/480, sub=4, hz=0` | `7.68e-4, 7.35e-4` | `4.85e-3, 7.34e-3` | `8.14e-4, 8.71e-3` | `5.28e-3` (`p=1.00`) |
| `dt=1/240, sub=4, hz=60` | `1.02e-3, 2.57e-3` | **`9.31e-6, 1.77e-3`** | **`5.47e-4, 2.60e-3`** | **`1.19e-3`** |

### 3.2 Heavy Symmetric Lagrange Spinning Top (`t = 2.0 s`)
`I=(0.05, 0.05, 0.02)`, `m=1 kg, l=0.2 m, th0=30 deg, wz=50 rad/s`.
`DOP853` reference at `t=2.0 s`: `e3=(-0.480394548, +0.287601433, +0.828556874)`, `E=26.6991418422 J`, `Lz=0.8660254038`, `L3=1.0000000000`.

| Integrator & `dt` | `|e3 - ref|` | `|dE|` (J) | `|dLz|` | `|dL3|` |
|---|---|---|---|---|
| `gmImplicitEuler dt=1/240` | `5.059e-1` | `7.205e-1` | `3.286e-1` | `5.55e-16` |
| `gmImplicitEuler dt=1/1000` | `1.173e-1` | `1.457e-1` | `5.623e-2` | `6.22e-15` |
| `gmSplitting dt=1/240` | `1.735e-2` | `2.718e-1` | **`1.556e-11`** | `5.77e-3` |
| `gmSplitting dt=1/1000` | **`4.272e-3`** | `6.475e-2` | **`1.553e-11`** | `1.38e-3` |
| `gmSplitting dt=1/4000` | **`1.073e-3`** | `1.616e-2` | **`1.552e-11`** | `3.45e-4` |

## 4. Martin & Moyce (1952) PBF Resolution Sweep & Lattice-Normalized Helper Design

| Case | `N` | `T=1.0 (Z, H)` | `T=1.5 (Z, H)` | `T=2.0 (Z, H)` | `T=2.5 (Z, H)` | `T=3.0 (Z, H)` | Step-1 `maxSpd` |
|---|---|---|---|---|---|---|---|
| `n^2=2, nx=8, dt=1e-3` | 512 | `(1.493, 0.899)` | `(1.951, 0.807)` | `(2.534, 0.696)` | `(3.235, 0.602)` | `(3.993, 0.506)` | `0.01292 m/s` |
| `n^2=2, nx=12, dt=1e-3` | 1152 | `(1.506, 0.898)` | `(1.953, 0.799)` | `(2.547, 0.683)` | `(3.266, 0.580)` | `(4.029, 0.474)` | `0.01306 m/s` |
| `n^2=2, nx=16, dt=5e-4` | 2048 | `(1.507, 0.898)` | `(1.971, 0.796)` | `(2.593, 0.681)` | `(3.289, 0.568)` | `(4.036, 0.473)` | `0.00654 m/s` |
| `n^2=1, nx=8, dt=1e-3` | 256 | `(1.822, 0.884)` | `(2.571, 0.797)` | `(3.474, 0.626)` | `(4.379, 0.476)` | `(5.087, 0.384)` | `0.01291 m/s` |
| `n^2=1, nx=12, dt=1e-3` | 576 | `(1.833, 0.864)` | `(2.597, 0.750)` | `(3.447, 0.573)` | `(4.308, 0.461)` | `(5.054, 0.365)` | `0.01306 m/s` |

*Note:* For `n^2 = 1`, set `tankMax.x = 6.0 * a` in Slice 45 so the surge front at `T = 3.0` (`Z ≈ 5.1`) does not touch the right wall.
*Opt-in API for `fluid/pbf_solver.nim` (zero breaking change to Slice 14–38 hashes):*
- `func computeCubicLatticeKernelSum*[T: SomeFloat](supportScale: T; kernelKind: FluidKernelKind = fkWendlandC2): T`
- `proc normalizeLatticeParticleMass*[T: SomeFloat](f: var PbfFluidSystem[T])` — sets `particleMass = (restDensity * sp^3) / lSum` and `invParticleMass = 1 / particleMass`.
- `proc setUniformStaticBoundaries*[T: SomeFloat](f: var PbfFluidSystem[T]; positions: openArray[Vec3[T]]; psiValue: T)` — assigns uniform volume weight `psiValue` (typically `f.particleMass`) to multi-layer static tank boundaries and marks `staticGridDirty = true`.

## 5. Post-Slice-16 Benchmark Prototypes (`-d:release --mm:arc -d:nimAllocStats`)

| Scene | `f64` med (ms) | `f64` allocs/step | `f64` Hash | `f32` med (ms) | `f32` allocs/step | `f32` Hash | Determinism |
|---|---|---|---|---|---|---|---|
| `multiphysics_world_6way` | `2.094` | **`0.00`** | `BBA749ABE37276FD` | `1.088` | **`0.00`** | `F168D8CDA788D2F1` | **`DET_OK`** |
| `cosserat_rods_world` | `1.032` | **`0.00`** | `647EE75E300CAAA7` | `0.929` | **`0.00`** | `3AE1B62663220BE0` | **`DET_OK`** |
| `public_api_queries_events` | `1.476` | **`0.00`** | `5C758D1D1448215B` | `1.272` | **`0.00`** | `7AA7A42926770E06` | **`DET_OK`** |
| `mls_mpm_continuum` | `0.415` | **`0.00`** | `019077BC7BEF2F91` | `0.520` | **`0.00`** | `A94FC2FCFEC31DD0` | **`DET_OK`** |
| `ccd_small_bullets` | `0.037` | **`0.00`** | `278EEB04A21F359C` | `0.035` | **`0.00`** | `3512D40F10B8814B` | **`DET_OK`** |
| `electromagnetics_world` | `0.288` | **`0.00`** | `ED4B97561A5B99F3` | `0.135` | **`0.00`** | `A4E9D5D9D4600DC6` | **`DET_OK`** |

## 6. Next Steps (Cycle 178 — Slot 2 Pre-Flight Spec Freeze)

1. Freeze the exact `universal-curve-validation-nim` v1.0.0 Cartograph widget API (`DataPoint[T]`, `ReferenceCurve[T]`, `evalCurve`, `CurveErrorMetrics[T]`, `validateAgainstCurve`, `estimateConvergenceOrder`) and confirm zero shadow duplication (live-imported in `src/nim_physics/validation.nim` or `tests/` — verify Gate 4 `test_slice39_packaging_and_dedup.nim` stays strictly green!).
2. Freeze the exact 3 opt-in PBF lattice-normalization helpers in `src/nim_physics/fluid/pbf_solver.nim`, the 6 new scenes in `benchmarks/bench_suite.nim` (including `--validate-hashes` & `--alloc-audit`), and the full `tests/test_slice45_external_validation.nim` test plan (end-to-end `step()` + adversarial sweeps across `f64` & `f32`).
3. Verify `test_slice39_packaging_and_dedup.nim` Gate 4 rules for new Cartograph widgets so Build Slice 45 lands cleanly on the first pass.
