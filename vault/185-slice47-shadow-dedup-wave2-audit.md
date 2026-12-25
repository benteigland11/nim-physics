# Cycle 184 (Slot 0 — Build Slice 47 Research, Odd Hardening Track): Cartograph Shadow-Widget Deduplication Wave 2 Audit & Zero-Alloc Parity Probes

*Date:* 2026-12-24 (UTC-6) / 2026-12-25 UTC  
*Cycle:* 184 (Slot 0 of 4)  
*Track:* Odd Hardening, Usability, Performance & External Validation (Build Slice 47)

---

## 1. Triage for Build Slice 47

With all four original Hardening Backlog items marked `[DONE]` (Slices 39, 41, 43, 45), the single largest open hardening debt directly named in the project standing backlog is the **18 deferred Cartograph shadow widgets** left over from Slice 39 (tracked in Gate 4 of `tests/test_slice39_packaging_and_dedup.nim`):
- Current Gate 4 ledger: **42 total = 23 active `src/` + 1 `benchmarks/` = 24 live-imported (57.1%), 18 deferred shadow widgets**.
- Each deferred widget duplicates a core module in `cg/universal_*_nim/src/` alongside a parallel copy in `src/nim_physics/`.

### Scope Selected for Build Slice 47: Foundational Math, Integrators, Rotation, GenArena & Soft-Body Tier (9 Widgets)

Rather than attempting all 18 in one risky sweep (the remaining 9 include 4,700–9,300-line fluid solvers and collision/articulation subsystems), **Wave 2** targets the **9 cleanest, most foundational shadow widgets**, cutting deferred shadow duplication **in half (18 -> 9)** and raising Cartograph live-imported coverage from **24/42 (57.1%) -> 33/42 (78.6%)**:

| # | Cartograph Widget | Current Ver | `cg/` LOC | `src/` Counterpart | `src/` LOC | Wave 2 Action |
|---:|---|---:|---:|---|---:|---|
| 1 | `universal_aabb3d_nim` | v1.0.0 | 101 | `src/nim_physics/math/aabb.nim` | 77 | Upgrade widget **v1.0.0 -> v1.1.0**: generic zero-copy `aabbFromPoints[T, V]`; delegate all 10 ops via `from ... import nil` |
| 2 | `universal_quat3d_nim` | v1.0.0 | 215 | `src/nim_physics/math/quat.nim` | 211 | **Reuse v1.0.0 unchanged**: delegate all 17 ops via `from ... import nil` + inline converters; keep `isFinite(q)` in `src/` |
| 3 | `universal_inertia3d_nim` | v1.0.0 | 410 | `src/nim_physics/math/inertia.nim` | 342 | Upgrade widget **v1.0.0 -> v1.1.0**: add generic zero-copy `polyhedralMassProperties[T, V]` + `inertiaWorldInv`; delegate all 9 ops |
| 4 | `universal_symplectic_integrators_nim` | v1.0.0 | 90 | `src/nim_physics/integrators.nim` | 81 | **Reuse v1.0.0** (verify zero-alloc closure bridge or add generic callable overload in Slot 1) |
| 5 | `universal_rigid_rotation_nim` | v1.0.0 | 223 | `src/nim_physics/rotation_dynamics.nim` | 184 | Upgrade widget **v1.0.0 -> v1.1.0**: fix 1-ULP `normalize` (`T(1)/n` vs `/n`) + singular/non-finite `solve3x3` guard; delegate all 4 ops |
| 6 | `universal_gen_arena_nim` | v1.0.0 | 94 | `src/nim_physics/dynamics/arena.nim` | 352 | Upgrade widget **v1.0.0 -> v1.1.0**: add payload-free `GenSlotTable` (`allocSlot`/`freeSlot`/`isAlive`/`denseIndex`) so SoA `BodyArena[T]` delegates all generational bookkeeping |
| 7 | `universal_spatial_hash3d_nim` | v1.0.0 | 163 | `src/nim_physics/soft/spatial_hash.nim` | 163 | Upgrade widget **v1.0.0 -> v1.1.0**: generic zero-copy `rebuild[T, V]` & `queryPairs[T, V]` (100% backward compatible with `Point3[T]`); thin re-export |
| 8 | `universal_snh_xpbd_nim` | v1.2.0 | 282 | `src/nim_physics/soft/constraints.nim` | 284 | **Reuse v1.2.0 unchanged**: already has `invStiffScale` & `invThermalStretch`; bridge via stack-local `array[4, cgSnh.Vec3[T]]` (zero heap alloc) |
| 9 | `universal_cloth_bending_nim` | v1.0.0 | 180 | `src/nim_physics/soft/constraints.nim` (+ `soft/mesh.nim`) | 284 | **Reuse v1.0.0 unchanged**: bridge `solveDihedralBend`/`solveIsometricBend` via stack-local `array[4, cgBend.Vec3[T]]` + delegate `signedDihedralAngleAndGrad` & `computeIsometricQ` |

The remaining 9 deferred widgets (`gjk_epa3d`, `heightfield3d`, `static_bvh3d`, `rotational_ccd3d`, `dynamic_bvh3d`, `featherstone_aba`, `rheology3d`, `pbf_fluid3d`, `fluid_coupling3d`) are cleanly queued for Wave 3 (Collision/Articulation) and Wave 4 (Fluid).

---

## 2. Live Nim 2.4.4 Differential Parity & Allocation Probes

An ephemeral probe (`/tmp/cycle184_dedup_probe.nim`) was compiled and executed under `nim c -r -d:release` on both `--mm:arc` and `--mm:orc`, testing both `float64` and `float32` directly against live `src/nim_physics/` and `cg/universal_*_nim/src/`:

| Probe Target | `float64` (ARC & ORC) | `float32` (ARC & ORC) | Notes / Findings |
|---|---|---|---|
| `aabb.transformed` | **Bit-exact `true`** | **Bit-exact `true`** | Zero runtime drift |
| `quat.slerp` & `integrateWorldOmega` | **Bit-exact `true`** | **Bit-exact `true`** | Zero runtime drift |
| `inertia.symEigen3x3` | **Bit-exact `true`** | **Bit-exact `true`** | Identical Jacobi sweeps & principal ordering |
| `snh_xpbd` 4-vert stack bridge (`invThermalStretch=1.05`) | **Bit-exact `true`** (`maxDiff = 0.0`) | **Bit-exact `true`** (`maxDiff = 0.0`) | `array[4, cgSnh.Vec3[T]]` on stack, zero `seq` copy |
| `cloth_bend` 4-vert stack bridge (`solveDihedralBend`) | **Bit-exact `true`** (`maxDiff = 0.0`) | **Bit-exact `true`** (`maxDiff = 0.0`) | `array[4, cgBend.Vec3[T]]` on stack, zero `seq` copy |
| `rigid_rot.gyroImplicitEulerBody` (3 Newton iters) | **Bit-exact `true`** (`maxDiff = 0.0`) | **Bit-exact `true`** (`maxDiff = 0.0`) | Still needs singular/non-finite guard in `solve3x3` |
| `rigid_rot.freeRigidSplitStep` | **`false` (1-ULP trap caught!)** | **`false` (1-ULP trap caught!)** | Root cause found below! |
| `symplectic` closure bridge (500 Yoshida4 steps) | `occupiedMem` delta **`0 B`** | — | Still check raw `allocCount` in Slot 1 |

### Two Traps Caught Immediately in Slot 0

1. **Trap #1 — Namespace Collision from Widget-Internal `Vec3`/`vec3`/`Quat`:**
   - Importing `cg/universal_*_nim/src/*_lib` with plain `import ... as alias` still exports `vec3`, `Vec3`, `Quat` into the unqualified scope and triggers `Error: ambiguous call` against `nim_physics/math/vec3.nim`.
   - **Rule for Wave 2:** Every `src/` module bridging a Cartograph widget MUST use qualified-only `from cg/universal_<name>_nim/src/<lib> as cg<Alias> import nil`.
2. **Trap #2 — 1-ULP Drift in `universal_rigid_rotation_nim` `freeRigidSplitStep`:**
   - `cg/universal_rigid_rotation_nim/src/rigid_rotation_lib.nim:63` computes `Quat[T](x: q.x / n, y: q.y / n, z: q.z / n, w: q.w / n)`, whereas `src/nim_physics/math/quat.nim` (and `cg/universal_quat3d_nim`) computes `let inv = T(1) / n; Quat[T](x: q.x * inv, ...)`.
   - That 1-ULP difference breaks bit-exact hashes on `freeRigidSplitStep` / `gmSplitting` (used in `test_slice03_rotation` and `test_slice45_external_validation` Lagrange top).
   - **Fix:** Upgrade `universal_rigid_rotation_nim` v1.0.0 -> v1.1.0 to use `let inv = T(1) / n` (matching `quat3d_lib`) and add singular/non-finite determinant protection in `solve3x3`.

---

## 3. Cartograph Audit (Read-Only)

- Verified `.cartograph/departments` and `.cartograph/library` symlinks are live in `/workspace/nim-physics`.
- Checked `.cartograph/library/universal/`: 42 Nim widgets match `cg/` (42 widgets, 100% synced). No departments match physics/Nim (only `woodworking`).
- Planned Cartograph work for Build Slice 47:
  - **4 widgets reused unchanged:** `universal-quat3d-nim` v1.0.0, `universal-symplectic-integrators-nim` v1.0.0, `universal-snh-xpbd-nim` v1.2.0, `universal-cloth-bending-nim` v1.0.0.
  - **5 widgets upgraded (`v1.0.0 -> v1.1.0`) with new unit tests, `cartograph validate`, and `cartograph checkin`:**
    - `universal-aabb3d-nim` v1.1.0 (generic `aabbFromPoints[T, V]`)
    - `universal-inertia3d-nim` v1.1.0 (generic `polyhedralMassProperties[T, V]` + `inertiaWorldInv`)
    - `universal-rigid-rotation-nim` v1.1.0 (`inv = T(1)/n` in `normalize` + singular/non-finite `solve3x3`)
    - `universal-gen-arena-nim` v1.1.0 (payload-free `GenSlotTable` for SoA arenas)
    - `universal-spatial-hash3d-nim` v1.1.0 (generic `rebuild[T, V]` & `queryPairs[T, V]`)

---

## 4. Next Steps for Cycle 185 (Slot 1 — Deep Design & Zero-Alloc Prototyping)

1. Prototype all 5 widget v1.1.0 upgrades (`GenSlotTable`, generic `rebuild[T, V]`/`queryPairs[T, V]`, generic `aabbFromPoints[T, V]`, `inertia3d` + `inertiaWorldInv`, `rigid_rotation` `T(1)/n` + singular `solve3x3`) in an ephemeral probe and verify **bit-exact parity** + **`(allocCount: 0, deallocCount: 0)`** under `--mm:arc` and `--mm:orc`.
2. Measure raw `allocCount` on `symplectic_integrators` closure bridge (`proc(p: cgSymp.Vec3[T])` wrapping `AccelFn[T]`) — if the nested closure allocates an env per step, add a zero-alloc `step*[T, F]` template/generic overload to `universal-symplectic-integrators-nim` v1.1.0.
3. Audit `soft/mesh.nim` `computeIsometricQ` and `dynamics/arena.nim` `BodyHandle` serialization/hashing compatibility with `GenHandle`.
4. Benchmark hot-path codegen parity (`quat.rotate`, `aabb.overlaps`, `snh_xpbd`, `cloth_bending`, `spatial_hash`) to confirm GCC `-O3` completely elides the inline converters.
