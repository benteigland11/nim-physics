# 004 — Build Slice 1 Results: 3D Math Layer

*Cycle 3 (Slot 3, Build Wake) — 2026-12-17*

## 1. What Was Built

Implemented the Layer 0 generic 3D math layer specified in `001-math-and-nim-precision.md` §9 using the preferred `src/nim_physics/math/` subdirectory layout:

- `src/nim_physics/math/scalar.nim` — `eps[T]`, `isFinite[T]`, `relTol[T]` (using `std/fenv` and `std/math`)
- `src/nim_physics/math/vec3.nim` — `Vec3[T]`, arithmetic, `dot`, `cross`, `lengthSq`, `length`, `isFinite`, overflow/underflow-safe `tryNormalize` / `normalizeSafe` / `normalize`, `maxAbsDiff`, `approxEq`, `approxEqRel`
- `src/nim_physics/math/mat3.nim` — column-major `Mat3[T]` (`cols: array[3, Vec3[T]]`), `mat3FromColumns`, `zeroMat3`, `identity3`, `col`, `*` (matrix-vector and matrix-matrix), `transpose`, `determinant`, `inverse` (returns zero matrix when `|det| <= eps^2`), `trace`, `rotationX/Y/Z`, `orthonormalize` (Gram–Schmidt + cross product for `det = +1`), `maxAbsDiff`, `frobeniusNorm`
- `src/nim_physics/math/quat.nim` — Hamilton `(x, y, z, w)` `Quat[T]`, `identityQuat`, unary `-`, `*`, `conj`, `dot`, `normSq`, `norm`, `isFinite`, scaled `normalize`, `inverse`, `rotate`, `quatFromAxisAngle`, `quatFromRotationVector` (2-term Taylor branch below `theta^2 < sqrt(eps)`), `integrateWorldOmega` (optional `renormalize`), `toMat3`, Shepperd (1978) `toQuat`, shortest-path `nlerp` and `slerp`
- `src/nim_physics/math/transform.nim` — rigid `Transform[T]` (`rotation: Quat[T]`, `translation: Vec3[T]`), `transform`, `identityTransform`, `transformPoint`, `transformVector`, `*`, `inverse`
- `src/nim_physics/math/aabb.nim` — `Aabb[T]`, `aabb`, `aabbFromPoints`, `merge`, `expand`, closed `overlaps`, `contains` (point & AABB), `center`, `extent`, `surfaceArea`, exact `transformed` via `c' = R c + t`, `e' = |R| e`
- `src/nim_physics/math/inertia.nim` — `inertiaWorld`, `inertiaWorldInv`, `diagonalInertia`, `boxInertia`, `sphereInertia`
- `src/nim_physics/vec3.nim` — compatibility re-export of `nim_physics/math/vec3`
- `src/nim_physics.nim` — re-exports all math modules
- `tests/test_math_invariants.nim` — full §10 invariant suite across `float32` and `float64` (1,000 samples per single-op suite, 10,000 steps for M-Q12, fixed seeds)

## 2. Verification & Measured Maxima

All suites pass under `nimble test` (`test_math_invariants.nim` + unchanged `test_smoke.nim`) and compile/run cleanly under both `--mm:arc` and `--mm:orc`.

Notation: `u32 = epsilon(float32) ≈ 1.192e-7`, `u64 = epsilon(float64) ≈ 2.220e-16`.

| ID | Invariant | Measured f32 | Measured f64 | Calibrated Budget | Notes |
|---|---|---:|---:|---:|---|
| M-V1 | Cross anti-commutativity | 0.00u | 0.00u | 2u | Tightened from 4u |
| M-V2 | Jacobi identity | 1.47u | 1.56u | 6u | Tightened from 16u |
| M-V3 | Scalar triple product cyclic | 1.38u | 1.52u | 6u | Tightened from 8u |
| M-V4 | Lagrange identity | 2.63u | 2.48u | 8u | Tightened from 16u |
| M-V5 | Right-handed basis | exact | exact | exact | Pass |
| M-V6 | Safe normalize at extremes (1e±20 f32, 1e±200 f64) | 0.50u | 0.00u | 2u | Tightened from 4u; zero returns ok=false |
| M-M1 | Rotation matrix orthonormality | 7.50u | 7.00u | 16u | Loosened from 8u (2x margin: `toMat3(q)` squares `q` with ~1u norm err -> ~4u per entry, `R^T R` sums 3 products) |
| M-M2 | Proper rotation `det(R) - 1` | 7.50u | 8.00u | 16u | Loosened from 8u (f64 hit 8.00u: `det(R) = |q|^6` amplifies 1u norm err by 6x + det rounding) |
| M-M3 | Inverse rotation | 1.00u | 1.00u | 4u | Tightened from 8u |
| M-M4 | Composition & associativity | 2.25u | 2.38u | 8u | Kept 8u |
| M-M5 | Orthonormalize repairs 1e-3 drift (ortho / det) | 2.00u / 2.00u | 2.00u / 2.00u | 6u | Tightened from 8u |
| M-Q1 | Unit norm preserved | 1.00u | 1.00u | 2u | Kept 2u |
| M-Q2 | Product preserves norm | 2.00u | 2.00u | 4u | Kept 4u |
| M-Q3 | Conjugate is inverse | 2.00u | 2.00u | 4u | Kept 4u |
| M-Q4 | Rotation preserves length & angles | 5.39u | 6.33u | 16u | Kept 16u |
| M-Q5 | `toMat3(q) v = rotate(q, v)` | 2.29u | 2.17u | 8u | Tightened from 16u |
| M-Q6 | Double cover `rotate(-q, v) = rotate(q, v)` | 0.00u | 0.00u | 2u | Tightened from 8u |
| M-Q7 | Hamilton composition order | 6.28u | 5.50u | 16u | Kept 16u |
| M-Q8 | Round trip `q -> R -> q` incl. near-180° | 5.15u | 7.21u | 16u | Kept 16u; Shepperd selection stable at π ± 1e-3 |
| M-Q9 | Round trip `R -> q -> R` incl. near-180° | 7.00u | 5.00u | 16u | Kept 16u |
| M-Q10 | Axis-angle (`z`, π/2) | 0.50u | 1.00u | 4u | Tightened from 8u |
| M-Q11 | Exp map general / small-angle branch continuity | 2.97u / 0.00u | 2.75u / 0.50u | 8u / 2u | Branch tightened from 8u to 2u |
| M-Q12 | 10,000-step integration drift (renorm / raw) | 1.50u / 35.0u | 1.50u / 37.0u | 4u (renorm) | Raw exp-map drift is only ~35–37u over 10k steps |
| M-Q13 | `slerp`/`nlerp` endpoints, unit norm, shortest path | 1.50u | 1.50u | 4u | Tightened from 8u |
| M-T1 | Transform associativity | 2.36u | 2.13u | 16u | Tightened from 32u after scaling by input magnitudes `|p|+|ta|+|tb|+|tc|` |
| M-T2 | Transform inverse | 3.49u | 3.37u | 12u | Tightened from 32u |
| M-T3 | Transform identity | 3.88u | 2.89u | 8u | Loosened from 4u (f32 measured 3.88u; 2x margin) |
| M-A1 | Tight bound from points | exact | exact | exact | Pass |
| M-A2 | Merge invariants | exact | exact | exact | Pass |
| M-A3/A4 | Transformed AABB contains corners & is tight | 4.58u | 2.65u | 12u | Tightened from 16u |
| M-A5 | Overlap symmetry, self, touching faces | exact | exact | exact | Pass |
| M-A6 | Surface area translation invariance | 8.41u | 9.00u | 20u | Loosened from 4u: shifting thin random boxes by `|shift| >> extent` loses bits in `(max+s)-(min+s)` |
| M-I1 | Inertia symmetry preserved | 0.57u | 0.54u | 4u | Tightened from 8u |
| M-I2 | Similarity invariants (trace / det) | 6.06u / 15.85u | 5.30u / 15.18u | 16u / 32u | Det loosened from 16u to 32u (`det(R I R^T) = det(R)^2 det(I)` amplifies `det(R)` error 2x + 3x3 det rounding) |
| M-I3 | Rotation equivariance (90° Z swaps Ixx/Iyy) | 0.06u | 0.05u | 2u | Tightened from 8u |
| M-I4 | Inverse consistency | 4.00u | 5.71u | 16u | Tightened from 32u |
| M-D1 | Determinism (same seed, repeated run) | bitwise eq | bitwise eq | exact | Pass |

## 3. Cartograph Search, Reuse, and Extraction

- **Pre-build search:** Verified `.cartograph/` symlink is active. Searched `.cartograph/departments/` (only `woodworking`) and `.cartograph/library/` (only `modeling/` and `modeling-sendcutsend-dfm-python`). No Nim or math/physics widgets existed yet, so no existing widgets could be reused for Slice 1.
- **Extracted and checked in (both passed `cartograph validate`):**
  1. `universal-quat3d-nim` v1.0.0 (`cg/universal_quat3d_nim/`, checked into `Widget_Library/universal/universal-quat3d-nim`) — self-contained generic 3D Hamilton quaternion library with scaled normalization, Shepperd `toQuat`, exponential map, and shortest-path `slerp`/`nlerp`.
  2. `universal-aabb3d-nim` v1.0.0 (`cg/universal_aabb3d_nim/`, checked into `Widget_Library/universal/universal-aabb3d-nim`) — self-contained generic 3D AABB library with point-set fitting, merge, expand, closed overlap/containment, surface area, and exact absolute-rotation transformed bounds.

## 4. Implementation Notes & Newly Discovered Open Questions

- **Nim module-name vs. constructor-name clash:** Inside generic `proc`/`func` bodies, writing `vec3[T](...)` when module `vec3` is imported collides with the module symbol (`vec3: void`). Letting Nim infer `T` from typed arguments (`vec3(T(1), T(0), T(0))`) resolves cleanly to the constructor proc. Worth remembering for all future generic modules (`quat`, `aabb`, `transform`).
- **Next build slice:** Build Slice 2 (integrators & rotational dynamics per `002-integrators-and-rotational-dynamics.md`) is unblocked now that `Quat`, `Mat3`, and inertia utilities are implemented and verified.
