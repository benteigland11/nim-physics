# 008 — Build Slice 2 Results: Integrators, Rotational Dynamics & Determinism

*Cycle 7 · Slot 3 (build) · 2026-12-17.* Implemented Layer 1 (time integrators, rigid-body rotational dynamics, and deterministic state hashing) per Notes 002 & 007, verified all numerical invariants across `float32`/`float64` under both `--mm:arc` and `--mm:orc`, and extracted three reusable Cartograph widgets.

---

## 1. What Was Built

- `config.nims` (repo root): passes `--passC:"-ffp-contract=off"` on GCC/Clang to eliminate FMA contraction drift between Debug, Release, Danger, and `-march=native`.
- `src/nim_physics/determinism.nim`:
  - `StateHasher` (canonical 64-bit FNV-1a) with `initStateHasher`, `update` (generic `T: SomeFloat`, `Vec3[T]`, `Quat[T]`), `updateUint64`, and `finish`. Normalizes `-0.0` to `+0.0` before hashing IEEE-754 bit patterns.
- `src/nim_physics/integrators.nim`:
  - `ParticleState[T]`, `AccelFn[T]`, compile-time exact Yoshida 4th-order constants (`YoshidaW1`, `YoshidaW0`, `YoshidaC1`, `YoshidaC2`, `YoshidaD1`, `YoshidaD2`).
  - `stepSymplecticEuler`, `stepVerlet` (kick-drift-kick), `stepYoshida4` (conservative smooth fields only), and `stepRK4` (accuracy reference).
- `src/nim_physics/rotation_dynamics.nim`:
  - `GyroMode` (`gmNone`, `gmImplicitEuler`, `gmSplitting`).
  - `eulerRhsBody`, `gyroImplicitEulerBody` (Catto/Bullet body-frame implicit Euler with exact analytical diagonal-inertia Jacobian and configurable Newton `iterations`), `freeRigidSplitStep` (McLachlan 1993 symmetric 2nd-order Lie–Poisson splitting), and `stepRigidRotation` (world-frame wrapper with Strang torque half-kicks for splitting mode).
- `src/nim_physics.nim`: re-exports `determinism`, `integrators`, and `rotation_dynamics`.
- `tests/test_integrators_and_rotation.nim`: full invariant suite (`I-1..I-5`, `R-1..R-7`, `D-1..D-3`) in `float64` and `float32`.

---

## 2. Measured Numerical Invariant Results (`nimble test`, Nim 2.4.4, GCC 14.2.0)

All 3 test files (`test_integrators_and_rotation.nim`, `test_math_invariants.nim`, `test_smoke.nim`) pass under both `--mm:arc` and `--mm:orc`.

| ID | Invariant | `float64` Measured | `float32` Measured | Status |
|---|---|---|---|---|
| I-1 | Harmonic oscillator order ratios (`h=0.05 -> 0.025`) | SE=`2.044`, Verlet=`4.003`, Yoshida4=`16.005`, RK4=`15.458` | Bounded err: Verlet=`1.420e-04`, Y4=`4.172e-07` | PASS |
| I-2 | Symplectic Euler exact invariant `Q` (1e5 steps) | max `|dQ|/Q = 4.646e-14` | max `|dQ|/Q = 1.221e-05` | PASS |
| I-3 | Kepler (`e=0.5`, 1e5 steps) energy vs RK4 control | Verlet `1.359e-04` (`win9/win0=1.000`), Y4 `4.792e-08`; RK4 9/9 monotone `8.55x` drift | Verlet (1e4 steps): `1.386e-04` | PASS |
| I-4 | Time reversibility (Verlet & Yoshida4) | `N=1000`: Verlet `9.593e-14`, Y4 `4.431e-14` | `N=200`: Verlet `1.974e-07`, Y4 `3.293e-06` | PASS |
| I-5 | Central-force angular momentum `x × v` (1e4 steps) | max `|dL| = 2.520e-14` | max `|dL| = 7.629e-06` | PASS |
| R-1 | Euler RHS sign (FD of split vs `L × w`) | `errL = 7.085e-07`, `errW = 4.136e-07` | — | PASS |
| R-2 | Lie–Poisson splitting `|L|` & energy (6000 steps) | rel `|d|L|| = 7.253e-15`, rel `|dE| = 1.735e-05` | rel `|d|L|| = 4.037e-05`, rel `|dE| = 8.265e-05` | PASS |
| R-3 | Implicit gyro `|L|`-non-increasing (6000 steps) | 0 increases; `|L|/|L0|`: 1-iter=`0.727252`, 2-iter=`0.727251`, 3-iter=`0.727251` | 0 increases; 1-iter=`0.727240` | PASS |
| R-4 | Axisymmetric top analytic `O(h^2)` convergence | `err(0.05)/err(0.025) = 3.993`, max `|dw3|` ratio = `4.063` | — | PASS |
| R-5 | Dzhanibekov intermediate-axis flips (100 s) | Splitting: `ax1=0, ax2=13, ax3=0`; Implicit: `ax1=0, ax2=13, ax3=0` | — | PASS |
| R-6 | World-frame `L` conservation + unit quaternion | rel `|dL_w| = 3.558e-13`, `||q|-1| = 3.331e-16` | rel `|dL_w| = 1.541e-04`, `||q|-1| = 1.192e-07` | PASS |
| R-7 / D-1 | Bitwise replay determinism (`StateHasher`) | `0xc9b80590c4f9202c` (identical Debug/Release/`-march=native`/ARC/ORC) | `0x10044f1c97caadc6` (identical Debug/Release/`-march=native`/ARC/ORC) | PASS |
| D-2 | `-0.0` / `+0.0` hash normalization | Identical | Identical | PASS |
| D-3 | Cross-precision f32 vs f64 (100 steps) | HO diff=`2.269e-07`, top diff=`5.906e-06` (budget `1.192e-02`) | — | PASS |

---

## 3. Physics Findings & Open Questions Answered

- **Cycle 1 open question answered (Newton iterations in `gyroImplicitEulerBody`):** Increasing Newton iterations from 1 to 2 or 3 changes final `|L|/|L0|` after 6000 steps only from `0.727252` to `0.727251`. The `|L|` dissipation is intrinsic to the 1st-order Backward Euler discretization (`|L2|^2 = |L1|^2 - h^2 |w2 × L2|^2`), not Newton truncation error. Keeping `iterations = 1` as default for `gmImplicitEuler` is optimal.
- **Axisymmetric top `w3` under McLachlan splitting:** While `|L|` is an exact Casimir invariant of every single axis sub-rotation, individual X and Y sub-rotations perturb `L_z` by `O(h)` and cancel to `O(h^2)` in the symmetric 5-stage composition. Max `|dw3|` converges cleanly as `O(h^2)` (measured ratio `4.063` on halving `h`).

---

## 4. Cartograph Search, Reuse & Extractions

- **Searched before building:** Confirmed `.cartograph/` symlink active; `.cartograph/departments/` has only `woodworking`; `.cartograph/library/` had only `universal-quat3d-nim`, `universal-aabb3d-nim`, and 5 Python `modeling` widgets. No existing widgets matched integrators, rotational dynamics, or float state hashing.
- **Extracted, validated (`cartograph validate`), and checked in (`cartograph checkin`):**
  1. `universal-fp-state-hash-nim` v1.0.0 — canonical 64-bit FNV-1a floating-point state hasher with `-0.0` normalization.
  2. `universal-symplectic-integrators-nim` v1.0.0 — generic 3D Semi-implicit Euler, Verlet, Yoshida4, and RK4 ODE integrators.
  3. `universal-rigid-rotation-nim` v1.0.0 — generic 3D Catto/Bullet implicit Euler gyroscopic solver and McLachlan Lie–Poisson splitting.
