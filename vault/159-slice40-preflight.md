# 159 — Build Slice 40 Pre-Flight Spec Freeze: 3D Lie-Theoretic XPBD Cosserat Rods

**Cycle:** 158 (Slot 2 — Pre-Flight Spec Freeze & Live Integration Verification)  
**Target Build Slice:** Build Slice 40 (**Even — Creative Physics Exploration Track**)  
**Live Prototype:** `vault/prototypes/cycle158_slice40_preflight.nim`  
**Date:** 2026-12-23  

---

## 1. Frozen Architecture & Zero-Duplication Cartograph Plan

Build Slice 40 introduces **3D Lie-theoretic XPBD Cosserat rods** (stretch, shear, bending, torsion, Steiner transverse rotary inertia, $mathbf{J}^{-1}$-preconditioned Catto implicit gyroscopic torque, closed-loop self-contact, and two-way rigid–rod coupling inside `PhysicsWorld[T].step()` & `stepParallel()`) with **zero shadow duplication**:

1. **NEW Cartograph Widget `universal-cosserat-rod3d-nim` v1.0.0** (`cg/universal_cosserat_rod3d_nim/src/cosserat_rod3d_lib.nim`):
   - Zero external dependencies (`"dependencies": []`, generic `T: SomeFloat` for `float32` and `float64`).
   - Created via `cartograph create`, validated via `cartograph validate`, checked in via `cartograph checkin`, and installed into `cg/universal_cosserat_rod3d_nim/`.
   - Exports:
     - **Types:** `RodVec3*[T]`, `RodMat3*[T]`, `RodQuat*[T]`, `RodSolveMode* = enum rsmBlock3x3, rsmScalarGS`, `RodPlane*[T]`, `CosseratRodCore*[T]`.
     - **Exact $SO(3)$ Lie Group & Preconditioned Gyro:** `expMapQuat`, `logMapQuat`, `boxplus`, `boxminus`, `rightJacobian`, `rightJacobianInv` (nonsingular half-angle $d_2(	heta)$), `solveSpd3`, `solveImplicitGyroPrecond`.
     - **Exact Analytic Narrowphase:** `closestSegmentSegment` (Ericson §5.1.9), `closestSegmentBoxLocal` (zero-alloc stack `array[10, T]` piecewise-quadratic solver).
     - **Rod Constructors & Solver:** `initStraightRodCore`, `initHelicalRodCore`, `initCircularRingRodCore`, `setNodeFixed`, `solveRodElement`, `solveRodPlanes`, `solveRodSelfContacts`, `predictRodNodes`, `updateRodVelocities`, `stepRodCoreSubstep`.
2. **Thin Engine Wrapper `src/nim_physics/soft/cosserat_rod.nim`** (live-imports `cg/universal_cosserat_rod3d_nim/src/cosserat_rod3d_lib`):
   - Re-exports Lie/narrowphase primitives and wraps `CosseratRodCore[T]` inside `CosseratRod3D*[T]` alongside `attachments*: seq[RodAttachment[T]]` (`RodAttachKind = enum rakPin, rakWeld`, `body: BodyHandle`, `localAnchor: Vec3[T]`, `localRotOffset: Quat[T]`, `compliance: T`, `collideAttached: bool = false`).
   - Provides ergonomic `Vec3[T]` / `Quat[T]` constructors (`initStraightRod`, `initHelicalRod`, `initCircularRingRod`, `addRodPlane`, `attachPin`, `attachWeld`, `pinNode`, `clampNode`) and `hashCosseratRod(h: var StateHasher; rod: CosseratRod3D[T])` reusing `determinism.nim` (`universal_fp_state_hash_nim`).
   - Imports only `cg/universal_cosserat_rod3d_nim/src/cosserat_rod3d_lib`, `../math/[vec3, mat3, quat]`, `../determinism`, and `../dynamics/arena` (**zero circular imports**).
3. **`PhysicsWorld[T]` Integration (`src/nim_physics/dynamics/world.nim` & `src/nim_physics.nim`):**
   - `world.nim` imports `../soft/cosserat_rod` and adds `cosseratRods*: seq[CosseratRod3D[T]]` to `PhysicsWorld[T]`.
   - Public world helpers: `addCosseratRod*(w, rod): int32`, `stepCosseratRodsSubstep(w, h)`.
   - Lockstep 1:1 call `if w.cosseratRods.len > 0: w.stepCosseratRodsSubstep(h)` right after `stepArticulationsSubstep` in **all 4 `step()` substep branches** (`soCanonical`, `soColoredScalar`, `soColoredSimd` wide4 & scalar) and **all 3 `stepParallel()` substep branches** (serial main-thread execution guarantees exact `step == stepParallel` bit parity).
   - `worldStateHash` hashes `w.cosseratRods` **only when `w.cosseratRods.len > 0`**, preserving 100% bit-exact hashes for all existing rigid-body & articulation suites.
   - Export `cosserat_rod` from `src/nim_physics.nim`.

---

## 2. Seven Integration Traps Caught & Resolved in Live Pre-Flight Audit

| # | Trap Caught in Live Audit | Root Cause | Frozen Resolution |
| :--- | :--- | :--- | :--- |
| **1** | **Deferred `deltaPos`/`deltaRotVec` in `world.nim`** | `integrateBodyPosition` accumulates `states[ib].deltaPos` & `deltaRotVec` during substeps and commits to `sims[ib].pos`/`rot` only in `finishStepPostSolve(dt)`. | Read `liveBodyPose(w, ib)` from `sim.pos + st.deltaPos` and `normalize(quatFromRotationVector(st.deltaRotVec) * sim.rot)`; write two-way impulses back to `deltaPos`, `deltaRotVec` (exact $SO(3)$ `logMapQuat(newRot * conj(sim.rot))`), `linVel`, `angVel`, and call `w.wakeIslandOf(ib)` if sleeping. |
| **2** | **Attached-body self-contact fight (`f32`)** | Caught live on `P3`: sphere bob (`r=0.08`) pinned at node 10 had `dist ~ 1e-7 > 1e-12` in `f32`, causing `solveRodWorldContacts` to push node 10 out by `r_sphere + r_rod = 0.09 m`. | Add `collideAttached: bool = false` on `RodAttachment[T]`; skip rod–rigid contact between element `(a, b)` and body `ib` when `ib` is attached to `a` or `b` with `not collideAttached`. |
| **3** | **`skCapsule` local axis convention** | `src/nim_physics/collision/shapes.nim` orients capsules along local **Y** (`±halfHeight`, `capsuleRadius`), not Z. | Use `rotate(bRot, vec3(0, shape.halfHeight, 0))` for segment-vs-capsule narrowphase. |
| **4** | **Nim generic default-arg typing** | `dir: Vec3[T] = vec3(T(0), T(0), T(1))` fails to instantiate for `float32` in Nim 2.4.4. | Use `default(Vec3[T])` / `default(Quat[T])` in signatures and substitute canonical defaults inside proc bodies. |
| **5** | **`nim_physics/math` API names** | `quat.nim` exports `conj` & `toMat3` (not `conjugate`/`mat3FromQuat`); `mat3.nim` exports `identity3`, `mat3FromColumns`, `col`, `skew`. | Use exact `nim_physics/math` identifiers in `cosserat_rod.nim` and `world.nim`. |
| **6** | **Gate 4 Cartograph ledger in `test_slice39`** | `tests/test_slice39_packaging_and_dedup.nim` asserts `allWidgets.len == 36` and `activeSrc.len == 17`. | Update Gate 4 in Slice 40 to `allWidgets.len == 37`, `activeSrc.len == 18`, adding `"universal_cosserat_rod3d_nim"` to `ExpectedActiveSrc` (`deferred.len` remains `18`). |
| **7** | **`AllocStats` private fields** | `system.AllocStats` fields are private in Nim 2.4.4; compare `$(a1 - a0) == "(allocCount: 0, deallocCount: 0)"`. | Use `$(a1 - a0)` in Slice 40 zero-alloc test gate under `-d:nimAllocStats`. |

---

## 3. Live Pre-Flight Verification Results (`vault/prototypes/cycle158_slice40_preflight.nim`)

Compiled and run directly against live `src/nim_physics` with `-d:release -d:nimAllocStats` under both `--mm:arc` and `--mm:orc`:

| Pre-Flight Check | `float64` (ARC == ORC) | `float32` (ARC == ORC) | Status |
| :--- | :--- | :--- | :--- |
| **P1** World Torsional Pendulum (`deltaRotVec` lockstep) | `3.61608 s` vs `3.61511 s` (`0.027%`) | `3.61621 s` vs `3.61511 s` (`0.031%`) | **PASS** |
| **P2a** Dynamic `skSphere` Impact on Taut Rod | `finalY=0.5716`, `vy=+1.6969`, `minY=0.0377` | `finalY=0.5717`, `vy=+1.6969`, `minY=0.0377` | **PASS** |
| **P2b** Rotated `skBox` (OBB) Impact on Taut Rod | `finalY=0.4597`, `vy=+1.3481`, `minY=0.0416` | `finalY=0.4597`, `vy=+1.3481`, `minY=0.0416` | **PASS** |
| **P2c** Y-Axis `skCapsule` Impact on Taut Rod | `finalY=0.6680`, `vy=+1.6817`, `minY=0.0974` | `finalY=0.6680`, `vy=+1.6817`, `minY=0.0974` | **PASS** |
| **P3** Mass-Ratio Sweep `1:1, 1:10, 1:100, 1:1000` | `maxGap = 1.11e-16 m` | `maxGap = 2.98e-08 m` | **PASS** |
| **P4** Steady-State Heap Allocations (`-d:nimAllocStats`) | `(allocCount: 0, deallocCount: 0)` | `(allocCount: 0, deallocCount: 0)` | **PASS** |
| **P5** Bitwise `ARC == ORC` State Hash | `0x37028a4e5cca2ecd` | `0xbb2a000caa64e139` | **PASS** |

---

## 4. Frozen Build Slice 40 Test Plan (`tests/test_slice40_cosserat_rods.nim`)

All 10 gates must pass in **both `float64` and `float32`**:

1. **S40-1 (Exact $SO(3)$ Lie Jacobians):** Central finite-difference verification of $partialmathbf{C}_v/partialmathbf{p}, partialmathbf{C}_v/partialoldsymbol{phi}, partialmathbf{C}_u/partialoldsymbol{phi}$ and rotational invariance across $	heta in {10^{-7}, 0.7, 2.5, 3.13}	ext{ rad}$ (`< 1e-8` f64 / `< 1e-3` f32).
2. **S40-2 (Timoshenko Cantilever Slenderness Adversarial Sweep):** `L/r in {5, 10, 50, 200, 1000}` + Young's modulus sweep `E in {1e5, 1e7, 1e9}` Pa via `PhysicsWorld[T].step()` (`< 1%` deflection error, zero shear locking) + 45°-rotated `I1/I2 = 100` anisotropic ribbon (`< 2%`).
3. **S40-3 (Saint-Venant Torsion & Double-Cover Smoothness):** Twist through $pi, 2pi, 4pi$ (`< 1%` error in `f64` & `f32`, no $2pi$ jump).
4. **S40-4 (Exact Gravity Catenary Equilibrium):** End-to-end `PhysicsWorld[T].step()` sag matches analytical catenary to `< 1%`.
5. **S40-5 (Michell Twisted Ring Instability + Self-Contact):** $
u = 0, n_{	ext{crit}} = sqrt{3}$ — 1-turn stays planar (`< 1e-3 m`), 2-turn buckles into 3D figure-8 (`> 0.15 m`) with stable segment–segment self-contact.
6. **S40-6 (End-to-End Two-Way Rigid–Rod Coupling via `PhysicsWorld[T].step()`):**
   - Zero-G welded box + rod linear/angular momentum conservation.
   - Torsional pendulum period match (`< 1%`).
   - Dynamic `skSphere`, rotated `skBox` (OBB), and Y-axis `skCapsule` impacts on taut rod (zero tunneling + frictional spin).
7. **S40-7 (Adversarial Mass-Ratio Sweep):** Hanging pinned rigid bob across `1:1, 1:10, 1:100, 1:1000` mass ratios inside `PhysicsWorld[T].step()` (`gap < 1e-3 m`, finite, no blow-up).
8. **S40-8 (Bitwise Determinism & Parallel Parity):** `step() == stepParallel()` (`worldStateHash` identical across serial, 1, 4 threads) and `ARC == ORC`.
9. **S40-9 (Zero Steady-State Allocations & Regression Gate):** `0` steady-state allocs under `-d:nimAllocStats`, full `nimble test` (**40/40 suites PASS**, including updated Gate 4 `37/18/18` ledger), and `nimble bench_allocs` green.
10. **S40-10 (Clean Packaging Gate):** `nimble verify_pkg` PASS across local install, git-URL install, and `nimble develop`, verifying external `import nim_physics` sees `CosseratRod3D`.
