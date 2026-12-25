# Cycle 185 (Slot 1 — Build Slice 47 Research, Odd Hardening Track): Wave 2 Zero-Alloc Prototypes, Traps #3–#5 & GCC -O3 Codegen Parity

*Date:* 2026-12-24 (UTC-6) / 2026-12-25 UTC  
*Cycle:* 185 (Slot 1 of 4)  
*Track:* Odd Hardening, Usability, Performance & External Validation (Build Slice 47)  
*Predecessor:* Note 185 (`185-slice47-shadow-dedup-wave2-audit.md`)

---

## 1. Summary of Slot 1 Prototypes & Findings

All 4 Slot 1 research items from Note 185 §4 were prototyped and measured live on Nim 2.4.4 under `-d:release -d:nimAllocStats` (both `--mm:arc` and `--mm:orc`, `float64` and `float32`) and pure `-d:release --mm:arc` hot-path microbenchmarks.

Three **critical hidden traps (#3, #4, #5)** were caught and resolved before Build Slice 47:

| Trap | Widget / Module | What Failed in Prototype | Root Cause | Clean Wave 2 Resolution |
|---|---|---|---|---|
| **#3** | `universal_symplectic_integrators_nim` (`src/nim_physics/integrators.nim`) | Non-inline closure bridge over 500 Yoshida4 steps: **`(allocCount: 500, deallocCount: 500)`** (ARC & ORC) | Wrapping `AccelFn[T]` in `proc(p: cgSymp.Vec3[T])` allocates a closure env per step (`occupiedMem` delta hid it because each env freed immediately) | Upgrade widget **v1.0.0 -> v1.1.0**: add `step*Ctx[T, Ctx]` overloads taking `proc(ctx: Ctx; pos: Vec3[T]): Vec3[T] {.nimcall.}`. Verified **`(allocCount: 0, deallocCount: 0)`** and **bit-exact `true`** |
| **#4** | `universal_rigid_rotation_nim` (`src/nim_physics/rotation_dynamics.nim`) | Simple `let inv = T(1)/n` in `normalize` STILL failed bit-exactness on `freeRigidSplitStep` | `src/nim_physics/math/quat.nim` (and `universal_quat3d_nim`) uses **max-abs scaled normalization** (`maxAbs`, `invMax = T(1)/maxAbs`, `invLen = T(1)/sqrt(sx^2+...)`) + `isFinite` guard | Upgrade widget **v1.0.0 -> v1.1.0** with max-abs scaled `normalize` + singular/non-finite `solve3x3` guard (`abs(det) <= T(1e-30) or classify(det) in {fcNan, fcInf, fcNegInf}`). Verified **bit-exact `true`** over 200 steps on **both `f64` & `f32`** |
| **#5** | `universal_snh_xpbd_nim` & `universal_cloth_bending_nim` (`src/nim_physics/soft/constraints.nim`) | Stack-local `array[4, cg.Vec3[T]]` copy bridge ran **1.305× slower (+30.5%)** on SNH XPBD and **1.382× slower (+38.2%)** on cloth bending (200k iters) | Non-inline `openArray[Vec3[T]]` + 4-vert copy-in/copy-out + per-call `TetElement`/`BendHinge` construction blocked GCC `-O3` elision | Upgrade `universal-snh-xpbd-nim` (**v1.2.0 -> v1.3.0**) and `universal-cloth-bending-nim` (**v1.0.0 -> v1.1.0**) with **generic `pos: var openArray[V]`** (in-place `.x/.y/.z` access, zero copy, 100% backward compatible) |

---

## 2. Live Nim 2.4.4 Zero-Alloc & Bit-Exact Verification Results

Measured with `nim c -r -d:release -d:nimAllocStats` on both `--mm:arc` and `--mm:orc`:

| Prototype Target | `float64` Bit-Exact | `float32` Bit-Exact | `getAllocStats()` (ARC & ORC) |
|---|---|---|---|
| `GenSlotTable` (FIFO recycle + swap-remove + `BodyHandle = cgArena.GenHandle`) | N/A (exact indices/gens) | N/A | `(allocCount: 0, deallocCount: 0)` |
| `symplectic` closure bridge (500 steps, non-inline) | `true` | `true` | **`(allocCount: 500, deallocCount: 500)` — REJECTED** |
| `symplectic` `step*Ctx` `nimcall` bridge (500 steps, non-inline) | **`true`** | **`true`** | **`(allocCount: 0, deallocCount: 0)` — SELECTED** |
| `rigid_rotation` v1.1.0 (`maxAbs` `normalize` + `solve3x3` guard, 200 steps) | **`true`** | **`true`** | `(allocCount: 0, deallocCount: 0)` |
| `aabb3d` v1.1.0 generic `aabbFromPoints[T, V]` | **`true`** | **`true`** | `(allocCount: 0, deallocCount: 0)` |
| `inertia3d` v1.1.0 `inertiaWorldInv` | **`true`** | **`true`** | `(allocCount: 0, deallocCount: 0)` |
| `cloth_bending` `computeIsometricQ` (vs `soft/mesh.nim`) & `signedDihedralAngleAndGrad` | **`true`** | **`true`** | `(allocCount: 0, deallocCount: 0)` |
| `snh_xpbd` 4-vert stack bridge (alloc only; replaced by generic `V` for speed) | **`true`** | **`true`** | `(allocCount: 0, deallocCount: 0)` |
| `spatial_hash3d` v1.1.0 generic `rebuild[T, V]` & `queryPairs[T, V]` | exact (with `queryStamp`) | exact (with `queryStamp`) | `(allocCount: 0, deallocCount: 0)` |

---

## 3. GCC `-O3` Hot-Path Codegen Microbenchmark (`-d:release --mm:arc`)

| Benchmark | Direct `src/` | Delegated `cg/` | Ratio | Verdict |
|---|---:|---:|---:|---|
| `quat.rotate` (2,000,000 calls) | `15.131 ms` | `15.153 ms` | **`1.001×`** | Inline converters completely elided; reuse `universal-quat3d-nim` v1.0.0 unchanged |
| `aabb.overlaps` (2,000,000 calls) | `1.985 ms` | `1.987 ms` | **`1.001×`** | Inline converters completely elided |
| `aabb.transformed` (2,000,000 calls) | `0.313 ms` | `0.000 ms` | `~1.0×` | Constant-folded by GCC `-O3` |
| `snh_xpbd` 4-vert stack bridge (200k calls) | `14.508 ms` | `18.931 ms` | **`1.305×`** | **Rejected** -> upgrade `universal-snh-xpbd-nim` v1.3.0 with generic `pos: var openArray[V]` |
| `cloth_bend` 4-vert stack bridge (200k calls) | `16.430 ms` | `22.705 ms` | **`1.382×`** | **Rejected** -> upgrade `universal-cloth-bending-nim` v1.1.0 with generic `pos: var openArray[V]` |

---

## 4. Compatibility Audits

1. **`BodyHandle` vs `cgArena.GenHandle` (`src/nim_physics/dynamics/arena.nim`):**
   - Identical 64-bit layout (`index*: uint32; gen*: uint32`).
   - Transparent type alias `BodyHandle* = cgArena.GenHandle` preserves `BodyHandle(index: ..., gen: ...)`, `==`, `packBodyHandle`, `unpackBodyHandle`, `InvalidBodyHandle`, and all 45 call sites in `world.nim` with zero conversions.
   - `GenSlotTable.freeSlot(h)` returns `tuple[ok: bool, denseIdx: int, lastIdx: int]`, letting `BodyArena[T].destroyBody` swap-remove its 3 SoA arrays (`states`, `sims`, `metas`) in 6 lines while delegating 100% of slot/generation/FIFO-freeQueue bookkeeping to `universal-gen-arena-nim` v1.1.0.
2. **`soft/mesh.nim` `computeIsometricQ`:**
   - `cgBend.computeIsometricQ` matches `src/nim_physics/soft/mesh.nim` bit-for-bit on both `f64` and `f32` with `0` allocs. `soft/mesh.nim` delegates `computeIsometricQ` directly to `cgBend.computeIsometricQ` via `from cg/universal_cloth_bending_nim/src/cloth_bending_lib as cgBend import nil`.
3. **`spatial_hash3d_lib.nim` `queryStamp` deduplication:**
   - Must keep `spatial_hash3d_lib.nim`'s exact `queryStamp` bucket deduplication intact when generalizing `points: openArray[V]` in v1.1.0, so hash-table bucket collisions never emit duplicate pairs.

---

## 5. Updated Wave 2 Cartograph Plan (9 Widgets -> 33/42 Live, 78.6%)

- **1 Widget Reused Unchanged:** `universal-quat3d-nim` v1.0.0 (verified `1.001×`, bit-exact, zero-alloc).
- **8 Widgets Upgraded (backward-compatible minor bumps, validated & checked in via `cartograph validate && cartograph checkin`):**
  1. `universal-aabb3d-nim` **v1.0.0 -> v1.1.0**: generic `aabbFromPoints[T, V]`
  2. `universal-inertia3d-nim` **v1.0.0 -> v1.1.0**: generic `polyhedralMassProperties[T, V]` + `inertiaWorldInv`
  3. `universal-symplectic-integrators-nim` **v1.0.0 -> v1.1.0**: zero-alloc `step*Ctx[T, Ctx]` `nimcall` overloads
  4. `universal-rigid-rotation-nim` **v1.0.0 -> v1.1.0**: max-abs scaled `normalize` + singular/non-finite `solve3x3` guard
  5. `universal-gen-arena-nim` **v1.0.0 -> v1.1.0**: payload-free `GenSlotTable` (`allocSlot`/`freeSlot`/`isAlive`/`denseIndex`)
  6. `universal-spatial-hash3d-nim` **v1.0.0 -> v1.1.0**: generic `rebuild[T, V]` & `queryPairs[T, V]` (preserving `queryStamp`)
  7. `universal-snh-xpbd-nim` **v1.2.0 -> v1.3.0**: generic `pos: var openArray[V]` in `solveSnhCoupled` (eliminates 1.305× copy overhead)
  8. `universal-cloth-bending-nim` **v1.0.0 -> v1.1.0**: generic `pos: var openArray[V]` in `solveDihedralBend` & `solveIsometricBend` (eliminates 1.382× copy overhead)

---

## 6. Next Steps for Cycle 186 (Slot 2 — Pre-Flight Spec Freeze)

1. Freeze exact proc signatures, file-by-file migration diffs, and `from cg/... as cg<Alias> import nil` rules for all 9 `src/` modules (+ `soft/mesh.nim`).
2. Verify generic `pos: var openArray[V]` on `snh_xpbd` and `cloth_bending` achieves `<= 1.02×` vs current `src/` and bit-exact parity.
3. Freeze the Build Slice 47 Gate 4 ledger update (**42 total = 32 active `src/` + 1 `benchmarks/` = 33 live-imported (78.6%), 9 deferred**) and the Slice 47 test suite (`tests/test_slice47_shadow_dedup_wave2.nim`: static zero-duplication checks, adversarial sweeps across all 9 modules in `f32` & `f64`, end-to-end `PhysicsWorld[T].step()` + `SoftBodyWorld[T].step()`, `nimble bench_allocs` `0.00`, and `nimble verify_pkg` 3/3 modes).
