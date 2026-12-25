# Cycle 186 (Slot 2 — Build Slice 47 Pre-Flight Spec Freeze, Odd Hardening Track): Cartograph Shadow-Widget Deduplication Wave 2

*Date:* 2026-12-24 (UTC-6) / 2026-12-25 UTC  
*Cycle:* 186 (Slot 2 of 4 — Pre-Flight Spec Freeze for Build Slice 47)  
*Track:* Odd Hardening, Usability, Performance & External Validation  
*Predecessors:* Note 185 (`185-slice47-shadow-dedup-wave2-audit.md`), Note 186 (`186-slice47-wave2-zero-alloc-and-codegen-prototypes.md`)

---

## 1. Final Live Pre-Flight Prototype: Generic `pos: var openArray[V]` on `snh_xpbd` & `cloth_bending`

Closed Slot 1's remaining performance question (Trap #5) on live Nim 2.4.4 (`-d:release --mm:arc` and `--mm:orc`, `--passC:-ffp-contract=off`, `400,000` iterations per kernel, 3 runs, plus `-d:nimAllocStats`):

| Kernel (400k iters) | Precision | Direct `src/` | Generic `pos: var openArray[V]` `cg/` | Ratio (median) | Bit-Exact | `getAllocStats()` (ARC & ORC) |
|---|---|---:|---:|---:|---|---|
| `solveStableNeoHookeanCoupled` | `float64` | `27.204 ms` | `26.715 ms` | **`0.982×`** (was `1.305×`) | **`true`** | `(0, 0)` |
| `solveStableNeoHookeanCoupled` | `float32` | `26.207 ms` | `26.464 ms` | **`1.010×`** (was `1.305×`) | **`true`** | `(0, 0)` |
| `solveDihedralBend` | `float64` | `31.700 ms` | `32.310 ms` | **`1.018×`** (was `1.382×`) | **`true`** | `(0, 0)` |
| `solveDihedralBend` | `float32` | `31.205 ms` | `32.147 ms` | **`1.031×`** (was `1.382×`) | **`true`** | `(0, 0)` |
| `solveIsometricBend` | `float64` | `10.772 ms` | `10.803 ms` | **`1.003×`** | **`true`** | `(0, 0)` |
| `solveIsometricBend` | `float32` | `11.224 ms` | `11.249 ms` | **`1.002×`** | **`true`** | `(0, 0)` |

**Two micro-details locked from this probe (Trap #6):**
1. In `src/nim_physics/soft/constraints.nim`'s `solveStableNeoHookeanCoupled` wrapper, hoist `let c0 = tet.dmInv.col(0); let c1 = tet.dmInv.col(1); let c2 = tet.dmInv.col(2)` before constructing `cgSnh.TetElement[T]` — calling `tet.dmInv.col(i).x/.y/.z` inline caused `f32` SNH to run at `1.071×` vs `1.010×` once hoisted.
2. In `universal-cloth-bending-nim` v1.1.0, mark `signedDihedralAngleAndGrad`, `solveDihedralBend`, and `solveIsometricBend` `{.inline.}` so GCC `-O3` eliminates the final ~1–2% cross-module call overhead on `f32` `solveDihedralBend`.

---

## 2. Frozen Cartograph Widget Plan (9 Widgets: 1 Reused Unchanged + 8 Minor Upgrades)

Every upgraded widget remains **100% backward-compatible** with its existing standalone tests and examples, has **zero external dependencies**, and must pass `cartograph validate && cartograph checkin` in `/workspace/nim-physics/cg/<widget>` before `src/` migration.

| # | Widget ID (`cg/` dir) | Bump | Exact Frozen API Additions / Fixes |
|---:|---|---|---|
| 1 | `universal-quat3d-nim` (`universal_quat3d_nim`) | **`v1.0.0` unchanged** | Reuse as-is (verified `1.001×`, bit-exact, zero-alloc). |
| 2 | `universal-aabb3d-nim` (`universal_aabb3d_nim`) | `v1.0.0 -> v1.1.0` | Generalize `func aabbFromPoints*[T: SomeFloat; V](pts: openArray[V]): Aabb[T] {.inline.}` reading `.x/.y/.z` (works for both `cgAabb.Vec3[T]` and `nim_physics.Vec3[T]`). |
| 3 | `universal-inertia3d-nim` (`universal_inertia3d_nim`) | `v1.0.0 -> v1.1.0` | Add `func inertiaWorldInv*[T: SomeFloat](iBodyInv: Mat3[T]; r: Mat3[T]): Mat3[T] {.inline, gcsafe.}` and generalize `func polyhedralMassProperties*[T: SomeFloat; V](verts: openArray[V]; tris: openArray[array[3, int32]]; density: T = T(1)): MassProperties[T] {.gcsafe.}`. |
| 4 | `universal-symplectic-integrators-nim` (`universal_symplectic_integrators_nim`) | `v1.0.0 -> v1.1.0` | Add zero-alloc `nimcall` overloads `stepSymplecticEulerCtx*[T: SomeFloat; Ctx]`, `stepVerletCtx*[T: SomeFloat; Ctx]`, `stepYoshida4Ctx*[T: SomeFloat; Ctx]`, `stepRK4Ctx*[T: SomeFloat; Ctx]` taking `a: proc(ctx: Ctx; pos: Vec3[T]): Vec3[T] {.nimcall.}` (resolves Trap #3: `500 -> 0` allocs). |
| 5 | `universal-rigid-rotation-nim` (`universal_rigid_rotation_nim`) | `v1.0.0 -> v1.1.0` | Upgrade `normalize` to max-abs scaled normalization + `isFinite` guard (resolves Trap #4: bit-exact `freeRigidSplitStep` on `f64` & `f32`); add singular/non-finite determinant guard `abs(det) <= T(1e-30) or classify(det) in {fcNan, fcInf, fcNegInf}` to `solve3x3`. |
| 6 | `universal-gen-arena-nim` (`universal_gen_arena_nim`) | `v1.0.0 -> v1.1.0` | Add payload-free `GenSlotTable* = object` with `initGenSlotTable*(initialCap = 64)`, `len*`, `isAlive*(h: GenHandle)`, `denseIndex*(h: GenHandle): int32`, `handleAt*(denseIdx: int): GenHandle`, `allocSlot*(t: var GenSlotTable): tuple[handle: GenHandle, denseIdx: int]`, `freeSlot*(t: var GenSlotTable; h: GenHandle): tuple[ok: bool, denseIdx: int, lastIdx: int]` (FIFO free-slot recycling, `gen == 0` skip on wrap, swap-remove metadata). |
| 7 | `universal-spatial-hash3d-nim` (`universal_spatial_hash3d_nim`) | `v1.0.0 -> v1.1.0` | Generalize `rebuild*[T: SomeFloat; V](sh: var SpatialHash3D[T]; points: openArray[V])` and `queryPairs*[T: SomeFloat; V](sh: var SpatialHash3D[T]; points: openArray[V]; radius: T; outPairs: var seq[SpatialHashPair])` reading `.x/.y/.z`, preserving `queryStamp` bucket deduplication. |
| 8 | `universal-snh-xpbd-nim` (`universal_snh_xpbd_nim`) | `v1.2.0 -> v1.3.0` | Generalize `func solveSnhCoupled*[T: SomeFloat; V](pos: var openArray[V]; invMass: openArray[T]; tet: TetElement[T]; gamma, dtSub: T; invStiffScale: T = T(1); invThermalStretch: T = T(1)) {.inline.}` (resolves Trap #5: `1.305× -> 0.982× f64 / 1.010× f32`, zero-alloc, bit-exact). |
| 9 | `universal-cloth-bending-nim` (`universal_cloth_bending_nim`) | `v1.0.0 -> v1.1.0` | Mark `signedDihedralAngleAndGrad` `{.inline.}` and generalize `solveDihedralBend*[T: SomeFloat; V]` & `solveIsometricBend*[T: SomeFloat; V]` with `pos: var openArray[V]` + `{.inline.}` (resolves Trap #5: `1.382× -> 1.018× f64`, zero-alloc, bit-exact). |

---

## 3. Frozen File-by-File `src/` Migration Spec (All 9 Modules + `soft/mesh.nim`)

**Import Hygiene Rule (Trap #1):** Every `src/` module MUST import its widget via `from cg/universal_<name>_nim/src/<lib> as cg<Alias> import nil` so widget-internal `Vec3`, `Mat3`, `Quat`, `vec3`, `+`, `*`, `dot`, `cross` never leak into `nim_physics`'s public namespace. Every wrapper uses `{.inline.}` converters (verified `1.001×` GCC `-O3` elision).

1. **`src/nim_physics/math/aabb.nim`** (`cgAabb`):
   - Keep `Aabb*[T: SomeFloat] = object` (`minPt`, `maxPt: Vec3[T]`) and public proc signatures unchanged.
   - Delegate all 10 operations (`aabbFromPoints`, `merge`, `expand`, `overlaps`, `contains(p)`, `contains(b)`, `center`, `extent`, `surfaceArea`, `transformed`) to `cgAabb.*`.
2. **`src/nim_physics/math/quat.nim`** (`cgQuat`):
   - Keep `Quat*[T: SomeFloat] = object` (`x, y, z, w: T`) and `isFinite(q)` in `src/`.
   - Delegate all 17 quaternion operations (`identityQuat`, unary `-`, `*`, `conj`, `dot`, `normSq`, `norm`, `normalize`, `inverse`, `rotate`, `quatFromAxisAngle`, `quatFromRotationVector`, `integrateWorldOmega`, `toMat3`, `toQuat`, `nlerp`, `slerp`) to `cgQuat.*`.
3. **`src/nim_physics/math/inertia.nim`** (`cgInertia`):
   - Keep `SymEigen3[T]` and `MassProperties[T]` (with `nim_physics` `Vec3[T]`/`Mat3[T]`) unchanged.
   - Delegate all 9 operations (`inertiaWorld`, `inertiaWorldInv`, `diagonalInertia`, `boxInertia`, `sphereInertia`, `capsuleInertia`, `symEigen3x3`, `polyhedralMassProperties`, `combineMassProperties`) to `cgInertia.*`. Remove duplicated Jacobi eigensolver and Mirtich/Kallay divergence-theorem loops from `src/`.
4. **`src/nim_physics/integrators.nim`** (`cgSymp`):
   - Re-export Yoshida constants from `cgSymp`.
   - Delegate `stepSymplecticEuler`, `stepVerlet`, `stepYoshida4`, `stepRK4` via zero-alloc `cgSymp.step*Ctx` passing `a: AccelFn[T]` as `ctx` and a module-level `{.nimcall.}` trampoline `proc accelTrampoline[T: SomeFloat](fn: AccelFn[T]; p: cgSymp.Vec3[T]): cgSymp.Vec3[T] {.nimcall.}`.
5. **`src/nim_physics/rotation_dynamics.nim`** (`cgRot`):
   - Keep `GyroMode*` enum (or alias `cgRot.GyroMode`) and public signatures unchanged.
   - Delegate `eulerRhsBody`, `gyroImplicitEulerBody`, `freeRigidSplitStep`, `stepRigidRotation` to `cgRot.*`. Remove duplicated `solve3x3` and McLachlan splitting loops from `src/`.
6. **`src/nim_physics/dynamics/arena.nim`** (`cgArena`):
   - Alias `BodyHandle* = cgArena.GenHandle` and `InvalidBodyHandle* = cgArena.InvalidGenHandle`.
   - Replace `BodyArena[T]`'s `slots`, `denseToSlot`, `freeQueue`, `freeHead` fields with `table*: cgArena.GenSlotTable`.
   - Delegate `len`, `isAlive`, `denseIndex`, `handleAt`, `createBody` slot allocation (`a.table.allocSlot()`), and `destroyBody` swap-remove bookkeeping (`a.table.freeSlot(h)`) to `cgArena.*`.
7. **`src/nim_physics/soft/spatial_hash.nim`** (`cgHash`):
   - Thin re-export wrapper: `SpatialHashPair* = cgHash.SpatialHashPair`, `SpatialHash3D*[T: SomeFloat] = cgHash.SpatialHash3D[T]`; delegate `initSpatialHash3D`, `rebuild`, `queryPairs`, `==`, `<` directly to `cgHash.*`. Remove duplicated hash-grid arrays and `queryStamp` loop from `src/`.
8. **`src/nim_physics/soft/constraints.nim`** (`cgSnh`, `cgBend`):
   - Delegate `lameParams` & `solveStableNeoHookeanCoupled` to `cgSnh.lameParams` & `cgSnh.solveSnhCoupled` (hoisting `c0/c1/c2 = tet.dmInv.col(0..2)`).
   - Delegate `signedDihedralAngleAndGrad`, `solveDihedralBend`, `solveIsometricBend` to `cgBend.*`.
   - Keep `solveDistance`, `solveSignedTetVolume`, `solveLra` in `src/`.
9. **`src/nim_physics/soft/mesh.nim`** (`cgBend`):
   - Delegate `computeIsometricQ` to `cgBend.computeIsometricQ`, removing the duplicated cotangent stencil body.

---

## 4. Frozen Gate 4 Ledger & Build Slice 47 Verification Plan

### Gate 4 Update (`tests/test_slice39_packaging_and_dedup.nim`)
- Total widgets: **42**
- Active `src/` live-imported: **23 -> 32** (adding the 9 Wave 2 widgets)
- Benchmark live-imported: **1** (`universal_bench_stats_nim`)
- **Total live-imported: 33 / 42 (78.6%)** (up from 24 / 42 = 57.1%)
- **Deferred shadow widgets: 9** (`dynamic_bvh3d`, `featherstone_aba`, `fluid_coupling3d`, `gjk_epa3d`, `heightfield3d`, `pbf_fluid3d`, `rheology3d`, `rotational_ccd3d`, `static_bvh3d`), queued for Wave 3 (Collision/Articulation) & Wave 4 (Fluid).

### Slice 47 Test Suite (`tests/test_slice47_shadow_dedup_wave2.nim`, 8 Gates `S47-1..S47-8`)
- **`S47-1` Static Zero-Duplication & Import Hygiene:** Verify all 9 `src/` files (+ `soft/mesh.nim`) import their `cg/` widget via `from cg/universal_*_nim/src/* as cg* import nil`, zero `../cg/` imports, and removed shadow bodies (`jacobi`, `solve3x3`, `freeQueue`, `queryStamp`, `mD = f * qT`, `arctan2(sinT, cosT)`, `cot0`) do not reappear in `src/`.
- **`S47-2` Math Adversarial Sweep (`aabb`, `quat`, `inertia`, `f32` & `f64`):** Extreme-scale quaternions (`1e-18` / `1e18` / non-finite), near-180° `slerp`, rotated AABB containment across 64 orientations, Mirtich polyhedral inertia on translated/rotated/scaled meshes + Steiner parallel-axis `combineMassProperties` vs analytical box/sphere/capsule.
- **`S47-3` Integrators & Rigid Rotation Adversarial Sweep (`f32` & `f64`):** Kepler/harmonic oscillator energy drift (Yoshida4 4th-order scaling `~O(h^4)`, symplectic Euler bounded oscillation), Dzhanibekov asymmetric-top energy & `||L||` conservation under `gmImplicitEuler` and `gmSplitFree`, singular/degenerate inertia guard in `solve3x3`.
- **`S47-4` `GenSlotTable` & `BodyArena` Adversarial Sweep:** 2,000 create/destroy churn cycles, stale-handle rejection, FIFO slot reuse order, swap-remove dense-index integrity, generation wrap-around (`gen != 0`).
- **`S47-5` `SpatialHash3D` Adversarial Sweep (`f32` & `f64`):** Dense clusters, negative coordinates, cell-boundary straddlers, hash-bucket collision deduplication (zero duplicate pairs vs $O(N^2)$ brute-force reference).
- **`S47-6` Soft-Body `SNH XPBD` & `Cloth Bending` Adversarial Sweep (`f32` & `f64`):** Inverted tet recovery, extreme stiffness/Poisson ratio (`nu in {0.25, 0.45, 0.49}`), thermal stretch `invThermalStretch != 1`, flat/90°/179° dihedral hinges, rank-1 isometric bending zero-mode check.
- **`S47-7` End-to-End `PhysicsWorld[T].step()` & `SoftBodyWorld[T].step()` Determinism & Invariants (`f32` & `f64`):** Multi-body rigid stack + gyroscopic top + soft SNH cube + cloth sheet stepped end-to-end through `step()` and `stepParallel()`, verifying `S == T1 == T4 == T8` bitwise state hash and finite bounded energy/penetration.
- **`S47-8` Packaging, Allocation & Full-Suite Regression Gates:**
  1. `nimble test` — **48/48** test files PASS (`0 [FAILED]`), including updated Gate 4 in `test_slice39_packaging_and_dedup.nim` and bit-exact hashes in all prior suites.
  2. `nimble examples` — **8/8** runnable examples PASS.
  3. `nimble bench_allocs` — **100% `0.00` Allocs/step** across all rows (ARC & ORC).
  4. `nimble verify_pkg` — **3/3** clean external-consumer modes PASS (local install, git-URL install, `nimble develop`).
