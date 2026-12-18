# 048 — Build Slice 12 Results: Reduced-Coordinate Articulations (Featherstone $O(n)$ ABA, Impulse Coupling & `PhysicsWorld` Integration)

**Date:** 2026-12-18  
**Cycle:** 47 (Slot 3 — Build Slice 12)  
**Builds on:** `045-featherstone-aba-spatial-algebra-and-articulations.md`, `046-articulation-impulse-coupling-limits-and-world-integration.md`, `047-slice12-preflight.md`  
**Toolchain:** Nim 2.4.4, `-d:release --mm:arc`

---

## 1. Summary of What Was Built

1. **`src/nim_physics/math/mat3.nim`**: Added generic inline `+`, `-`, `*(Mat3[T], T)`, `skew(Vec3[T])`, and `outer(Vec3[T], Vec3[T])`.
2. **`src/nim_physics/dynamics/spatial.nim`**: 6D Plücker spatial vector algebra (`SpatialVec[T]`, `SpatialTransform[T]`, `SpatialInertia[T]`, `Cholesky6[T]`, `applyMotion`, `applyMotionInv`, `applyForce`, `applyForceInv`, `crossMotion`, `crossForce`, `rigidBodySpatialInertia`, `transformInertiaToParent`, `solveSpd3`, `invSpd3`, `factorSpd6`, `solveChol6`), generic over `T: SomeFloat`.
3. **`src/nim_physics/dynamics/articulation.nim`**:
   - Unified fixed-base and floating-base tree articulations (`ajFixed`, `ajRevolute`, `ajPrismatic`, `ajSpherical`) with pre-allocated scratch buffers (`finalizeArticulation`) and direct `qWorld[i]` quaternion tracking (avoiding `Mat3 -> Quat` roundoff).
   - Featherstone $O(n)$ ABA (`computeAba`) with implicit joint PD stiffness/damping & rotor armature, and exact inverse $O(n)$ RNEA (`computeRnea`).
   - Symplectic Euler (`stepArticulationSE`) using body-frame spatial acceleration directly, and true 4-component Quaternion-ODE RK4 (`stepArticulationRk4`).
   - $O(d)/O(n)$ Featherstone impulse propagation (`querySpatialImpulseResponse`, `queryJointInvMass1`, `queryJointInvMass3`, `queryPairSpatialInvMass`, `applyImpulseFullTree`, `applyJointImpulse1`, `applyJointImpulse3`) reusing Pass 2 cached factors (`U1/D1/U3/D3inv/cholBase`).
   - 3-DOF spherical elliptical swing-cone and axial twist limit evaluation (`evalSphericalLimits`) directly reusing Cartograph widget `universal-swing-twist3d-nim`.
   - Canonical FNV-1a `hashArticulation` and `computeEnergyAndMomentum` diagnostics.
4. **`src/nim_physics/dynamics/world.nim`**:
   - Non-invasive `PhysicsWorld[T]` integration: `articulations*: seq[Articulation[T]]`, `addArticulation`, `destroyArticulation`, `getArticulationIdx`.
   - Deterministic read-only `DynamicBvh.queryAabb` (insertion-sorted canonical order) colliding articulated links against all 4 world collider kinds (`ckConvex`, `ckTriMesh`, `ckHeightField`, `ckCompound`) plus articulation-vs-articulation & self-collision pairs.
   - Bi-directional articulation ↔ maximal rigid-body impulse coupling with 2×2 Coulomb disk friction solved before normal impulse inside each Gauss-Seidel iteration (guaranteeing non-penetration under strong normal-tangent operational-space coupling) and `collideArtConvex` grazing guard eliminating the exact `dist == 0` contact dead zone.
   - Bitwise-identical `step` / `stepParallel` (`T = 1..8`) and backward-compatible `worldStateHash` (guarded by `if w.articulations.len > 0:`).
5. **`src/nim_physics.nim`**: Imported & exported `spatial` and `articulation`.
6. **`tests/test_slice12_articulations.nim`**: Full `ART-1 .. ART-10` unit & numerical invariant suite across both `float32` and `float64`.
7. **`benchmarks/bench_suite.nim`**: Added `articulation_ragdolls_8` (8 floating 7-link articulated ragdolls with 1-DOF + 3-DOF limits colliding with static floor + 8 dynamic maximal rigid boxes).

---

## 2. Verification Results (`nimble test` — 13/13 Test Suites Passed, 0 Regressions)

All 20 `ART-1 .. ART-10` gates passed across both `float32` and `float64`:

| Gate | Metric | `float32` (Measured) | `float64` (Measured) | Status |
|---|---|---|---|---|
| **ART-1** | ABA ↔ RNEA identity (fixed / floating tau / base wrench) | `5.662e-07` / `7.749e-07` / `4.490e-06` | `6.772e-15` / `2.179e-15` / `4.513e-15` | PASS |
| **ART-2** | 5 s double pendulum `|dE/E|` & 2 s floating arm `(dP, dL, dE)` | `1.363e-06` / `(1.308e-05, 1.151e-05, 9.537e-07)` | `1.244e-08` / `(5.220e-12, 6.880e-12, 2.466e-12)` | PASS |
| **ART-3** | 10,000:1 mass-ratio 5-link chain (heavy-tip & heavy-base, 2 s) | Finite, `0.0` joint stretch | Finite, `0.0` joint stretch | PASS |
| **ART-4** | Stiff implicit PD (`kp=1e5, kd=1e3 @ 60 Hz`) settle error | `7.182e-05 rad` | `7.178e-05 rad` | PASS |
| **ART-5** | $O(d)/O(n)$ impulse vs dense RNEA $M^{-1}$ (fixed / float / pair) | `5.960e-07` / `4.768e-07` / `7.629e-06` | `8.882e-16` / `8.882e-16` / `7.105e-15` | PASS |
| **ART-6** | Spherical swing/twist Jacobian FD err & driven bounds | `7.620e-04` / `8.142e-05`, `(0.500, 0.600, 0.400)` | `8.609e-10` / `2.146e-10`, `(0.500, 0.600, 0.400)` | PASS |
| **ART-7** | Elastic floating articulation ↔ maximal rigid body `(dP, dL, dKE)` | `(3.289e-05, 8.166e-06, 3.815e-06)` | `(3.284e-13, 8.238e-14, 4.974e-14)` | PASS |
| **ART-8** | 7-link ragdoll drop (floor + HF + TriMesh + Compound) | `maxPen = 4.58 mm`, `endKE = 3.507e-03 J` | `maxPen = 1.41 mm`, `endKE = 9.551e-05 J` | PASS |
| **ART-9** | Stiff-PD robot leg contact sag resistance (`< 10 mm`) | `maxPen = 1.22 mm` | `maxPen = 0.00 mm` | PASS |
| **ART-10** | `step` == `stepParallel(T=1..8)` bitwise hash + zero-art compat | `9D9167821700C955` (exact) | `031C8001C0B479DB` (exact) | PASS |

---

## 3. Benchmark & Zero-Alloc Audit (`articulation_ragdolls_8`)

8 floating 7-link articulated ragdolls (56 links total, 1-DOF revolute + 3-DOF spherical swing-twist limits) colliding with static floor + 8 dynamic maximal rigid boxes (`substeps = 4`, `dt = 1/60 s`):

### Release Timing (`-d:release --mm:arc --warmup=15 --frames=40 --validate-hashes`)
| Scenario | Precision | Med (ms) | IQR (ms) | p95 (ms) | Steps/s | Hash |
| --- | :---: | ---: | ---: | ---: | ---: | --- |
| `articulation_ragdolls_8 (T=1)` | f32 | 0.7840 | 0.1130 | 0.9289 | 1275.6 | `59E784948EA7DE2B` |
| `articulation_ragdolls_8_par (T=1..8)` | f32 | 0.7606–0.7655 | 0.1051–0.1382 | 0.9285–0.9461 | 1306.4–1314.8 | `59E784948EA7DE2B` |
| `articulation_ragdolls_8 (T=1)` | f64 | 0.7973 | 0.1748 | 0.9607 | 1254.3 | `E2979ABC4B9E3FAF` |
| `articulation_ragdolls_8_par (T=1..8)` | f64 | 0.7948–0.8128 | 0.1355–0.1741 | 0.9581–1.1858 | 1230.4–1258.2 | `E2979ABC4B9E3FAF` |

### Steady-State Allocation Audit (`-d:release -d:nimAllocStats --mm:arc --alloc-audit --warmup=10 --frames=20 --validate-hashes`)
- **`0.00 allocs/step`** across all 10 rows (`f32` & `f64`, serial + `T = 1, 2, 4, 8`).
- 100% bitwise-identical hashes across serial & `T = 1..8` (`45CD8D1F46598DCE` f32, `998D00E58AE3CCF7` f64).

---

## 4. Cartograph Backbone Summary

- **Searched:** `.cartograph/library/universal/` (25 Nim widgets) and `.cartograph/departments/`. Confirmed no Featherstone ABA or Plücker spatial algebra widget existed.
- **Reused:** `universal-swing-twist3d-nim` (`cg/universal_swing_twist3d_nim/src/swing_twist3d_lib.nim`) imported directly in `src/nim_physics/dynamics/articulation.nim` for 3-DOF spherical swing-twist decomposition and analytical limit Jacobians.
- **Extracted:** `universal-featherstone-aba-nim` v1.0.0 (`cg/universal_featherstone_aba_nim/`) — pure, self-contained generic `T: SomeFloat` 6D Plücker spatial algebra + unified fixed/floating-base $O(n)$ ABA & RNEA + implicit PD + $O(d)/O(n)$ impulse propagation + SE/Quaternion-ODE RK4 integrators.
  - `cartograph validate cg/universal_featherstone_aba_nim` → `{"status": "success", "message": "Widget is valid"}`
  - `cartograph checkin cg/universal_featherstone_aba_nim` → registered v1.0.0 in local library.

---

## 5. Implementation Findings & New Open Questions

1. **Exact-Grazing Contact Dead Zone in `collideWithSpeculative`:** Analytic `collideShapes` tests strict penetration while `gjkClosestShapes` skips `gjk.intersecting == true` or `distance == 0`, creating a zero-measure dead zone at `dist == 0` (and up to `~1e-3` in `f32` on large boxes). Guarded in `collideArtConvex` for articulations without changing legacy maximal-body hashes; worth auditing globally in a future narrowphase polish pass.
2. **Friction-Before-Normal GS Ordering for Coupled Operational-Space Inertia:** On bent articulated limbs, off-diagonal normal–tangent coupling `K_nt` is strong; solving 2×2 Coulomb disk friction *before* normal impulse in each iteration ensures `vn + bias >= 0` holds at the end of every iteration (cutting ragdoll peak penetration by 2.4×–4.8×).
3. **Future Enhancements (Next Queue):**
   - Parallel articulation dispatch across independent articulations in `stepParallel` (when articulations do not share a dynamic maximal-body island).
   - Raycast & shape-sweep queries against articulated link colliders (`world.raycast` / `world.sweepShape`).
   - Articulation-link contact warm-starting cache & closed-loop kinematic constraints (loop-closure joints).
