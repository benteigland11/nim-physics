# 064 — Build Slice 16 Results: Unified 4-Paradigm Multi-Physics Orchestrator, Hydrodynamic Viscosity/Surface Tension/Adhesion & Zero-Alloc RK4/Soft-Rigid Coupling

**Cycle:** 63 (Slot 3 — Build Slice 16)
**Date:** 2026-12-19
**Status:** Complete — All 17 `nimble test` suites pass; 24/24 Slice 16 tests (`RK4-Z1`, `HYD-1..4`, `MPW-1..8`) pass across `float32`/`float64`, Debug, Release `--mm:arc`, and Release `--mm:orc` with `0.00 allocs/step` and bitwise-exact `serial == T=1,2,4,8`; Cartograph widgets `universal-featherstone-aba-nim` and `universal-fluid-coupling3d-nim` upgraded to `v1.1.0`, validated, and checked in.

---

## 1. What Was Built

### 1.1 Zero-Allocation Articulation RK4 (`src/nim_physics/dynamics/articulation.nim`)
- Added `ArtRk4Scratch*[T: SomeFloat]`, `ensureRk4Scratch*`, and `stepArticulationRk4ZeroAlloc*`.
- Reuses all 10 stage buffers (`q0, dq0, k1q..k4q, k1v..k4v`) in place without allocating `seq[T]` per stage.
- Verified bitwise-identical to `stepArticulationRk4` (`maxDiff = 0.000e+00`) across `f32` and `f64` with `0.00 allocs/step`.

### 1.2 Zero-Allocation Soft–Rigid Coupling (`src/nim_physics/soft/coupling.nim`)
- Exported `RigidSnap*[T]` and added `SoftRigidScratch*[T]` (including `bvhStack*: seq[int32]` for the zero-alloc `DynamicBvh3D.queryAabb(aabb, outIds, stack)` overload).
- Added `stepSoftWithWorldZeroAlloc*` and refactored `stepSoftWithWorld*` as a backward-compatible wrapper around it.
- Eliminated both the 6 per-step temporary `seq` allocations and the hidden BVH stack allocation inside `queryAabb`.

### 1.3 Akinci (2013) Surface Tension & Adhesion Kernels (`src/nim_physics/fluid/kernels.nim`)
- Added `evalCohesionC*[T: SomeFloat](r, h: T): T` (Akinci et al. 2013, SIGGRAPH, Eq. 1) and `evalAdhesionA*[T: SomeFloat](r, h: T): T` (Eq. 7), generic over `float32` and `float64`.

### 1.4 Unified 4-Paradigm Orchestrator (`src/nim_physics/fluid/multiphysics_world.nim` + `src/nim_physics.nim`)
- Implemented `MultiPhysicsConfig[T]`, `MultiPhysicsCoupler[T]`, `initMultiPhysicsCoupler`, `registerRigid`, `registerSoft`, `registerArt`, `stepMultiPhysics`, `stepMultiPhysicsParallel`, and `multiPhysicsStateHash`.
- **Single tagged dynamic-boundary SoA & single CSR query:** All active Rigid, Soft, and Articulation Akinci boundary samples are flattened into one SoA buffer (`KindRigid`, `KindSoft`, `KindArt`), queried once per substep, and coupled through the unified additive Schur-complement denominator:
  $$S_i = S_i^{\text{fluid}} + S_i^{\text{rigid}} + S_i^{\text{soft}} + S_i^{\text{art}}$$
- **Zero-alloc substeps:** Embeds `SoftRigidScratch[T]` (calling `stepSoftWithWorldZeroAlloc`) and `ArtRk4Scratch[T]` (calling `stepArticulationRk4ZeroAlloc`), pre-sizes all `MultiPhysicsCoupler` and `PbfFluid` scratch buffers once before steady state.
- **Central Monaghan–Cleary Fluid–Solid Boundary Viscosity:** Conserves both linear ($\mathbf{P}$) and angular ($\mathbf{L}$) momentum across all 4 paradigms while transferring tangential shear/spin.
- **Opt-in Akinci (2013) Surface Tension & Fluid–Solid Adhesion:** Zero overhead when `surfaceTensionGamma == 0` / `adhesionBeta == 0`.
- **Direct Rigid–Articulation 2-Way Narrowphase Contact:** Uses `collideShapes` + Featherstone exact $6\times 6$ $K_L$ + PGS contact solver with precomputed `targetVn` so restitution is never unwound across PGS iterations.
- Re-exported `multiphysics_world` from `src/nim_physics.nim`.

---

## 2. Live Implementation Traps Caught & Resolved

1. **Hidden `DynamicBvh3D.queryAabb` stack allocation (2 allocs/step in `MPW-4`):**
   The 2-argument `w.bvh.queryAabb(sbAabb, scratch.candIds)` allocates an internal traversal stack every call. Adding `bvhStack*: seq[int32]` to `SoftRigidScratch[T]` and calling the 3-argument `w.bvh.queryAabb(sbAabb, scratch.candIds, scratch.bvhStack)` dropped `stepSoftWithWorldZeroAlloc` and `MPW-4` from `2.00` to **`0.00 allocs/step`**.
2. **Simultaneous multi-particle passivity at extreme `nuB = 50` (`HYD-2`):**
   When many fluid particles simultaneously exchange large boundary-viscosity impulses with a single light rigid body, applying pairwise-independent clamps against a frozen rigid snapshot can overshoot the rigid body's velocity and inject kinetic energy. Scaling each pair's passivity ceiling by the particle's active boundary-neighbor count `nB = max(1, de - ds)` **and** tracking live Gauss-Seidel rigid velocities (`vCur`, `wCur`) in the canonical ascending-`i` loop preserves exact $(\mathbf{P}, \mathbf{L})$ conservation AND strict passivity (`dKE <= 0`) even at `nuB = 50`.
3. **Zero-iteration PBF mode for isolated hydrodynamic tests:**
   Clamped `let iters = max(0, f.cfg.iterations)` in `multiphysics_world.nim` so `iterations = 0` cleanly isolates viscosity/surface-tension/adhesion from PBF density projection without skipping the rest of the step.

---

## 3. Verification & Measured Results

### 3.1 Full `nimble test` Suite
- **`nimble test` (all 17 test files):** **PASS (exit code 0)**.

### 3.2 Slice 16 Release ARC & ORC + `-d:nimAllocStats` Audit
Command:
`nim c -r -d:release --threads:on -d:nimAllocStats --mm:{arc,orc} --passC:"-ffp-contract=off" tests/test_slice16_multiphysics_world.nim`

- **Release `--mm:arc`:** **24/24 PASS** (`12/12 float64`, `12/12 float32`), `0.00 allocs/step` on all zero-alloc gates.
- **Release `--mm:orc`:** **24/24 PASS** (`12/12 float64`, `12/12 float32`), `0.00 allocs/step` on all zero-alloc gates.

Key measured invariants (Release `--mm:arc`, `-ffp-contract=off`):
| Gate | Metric | `float64` | `float32` | Status |
|---|---|---|---|---|
| `RK4-Z1` | Bitwise diff vs `stepArticulationRk4` / allocs | `0.000e+00` / `0.00 allocs/step` | `0.000e+00` / `0.00 allocs/step` | PASS |
| `HYD-1` | Monaghan–Cleary central `|dP|`, `|dL|` | machine-eps `< 1e-12` | `< 1e-4` | PASS |
| `HYD-2` | High-`nuB=50` passivity (`dKE <= 0`) & spin transfer | `dKE <= 0`, `|w| > 0` | `dKE <= 0`, `|w| > 0` | PASS |
| `HYD-3` | Akinci (2013) cohesion droplet rounding + `|dP|`, `|dL|` | aspect drops, `|dP|,|dL| < 1e-12` | aspect drops, `|dP|,|dL| < 1e-4` | PASS |
| `HYD-4` | Akinci (2013) fluid–solid adhesion + momentum | adheres, `|dP| < 1e-12` | adheres, `|dP| < 1e-4` | PASS |
| `MPW-1` | Direct Rigid–Art contact restitution `e=0.75`, `|dP|` | exact `e=0.75`, `|dP| < 1e-12` | `e≈0.75`, `|dP| < 1e-4` | PASS |
| `MPW-2` | Direct Rigid–Art oblique friction `mu=0.5` spin & passivity | `dKE <= 0`, spin induced | `dKE <= 0`, spin induced | PASS |
| `MPW-3` | Zero-G 4-paradigm collision `|dP|/|P0|` | `< 1e-12` | `< 1e-4` | PASS |
| `MPW-4` | `stepSoftWithWorldZeroAlloc` steady-state allocs | `0.00 allocs/step` | `0.00 allocs/step` | PASS |
| `MPW-5/6` | Full 4-paradigm bitwise determinism (`serial == T=1,2,4,8`) | 100% bitwise match | 100% bitwise match | PASS |
| `MPW-7` | 4-paradigm Archimedes buoyancy + Rigid–Art settling | stable equilibrium | stable equilibrium | PASS |
| `MPW-8` | Full 4-paradigm steady-state allocs (serial & `T=4`, all features on) | `0.00 allocs/step` | `0.00 allocs/step` | PASS |

### 3.3 Turbulent Morton Benchmark (`benchmarks/bench_suite.nim`)
Added `--scene=pbf_morton_mixed_16k` (32×32×16 = 16,384 pre-shuffled turbulent particles) and `--scene=pbf_morton_mixed_32k`.
Measured (`f32`, Release `--mm:arc`, `--threads:on`, `-d:nimAllocStats`, `--passC:"-ffp-contract=off"`, `--warmup=4 --frames=16 --alloc-audit --threads=8`):
- `pbf_morton_mixed_16k_morton0 (T=1)`: **`111.7485 ms`** med (`8.9 steps/s`, `0.00 allocs/step`, hash `20A0F6F0E09DD1BF`)
- `pbf_morton_mixed_16k_morton0_par (T=8)`: **`14.5903 ms`** med (`68.5 steps/s`, **`7.66×`** parallel scaling, `0.00 allocs/step`, hash `20A0F6F0E09DD1BF` — bitwise exact)
- `pbf_morton_mixed_16k_morton16 (T=1)`: **`93.5583 ms`** med (`10.7 steps/s`, **`1.19×`** Morton locality speedup, `0.00 allocs/step`, hash `492829AFE92347B2`)
- `pbf_morton_mixed_16k_morton16_par (T=8)`: **`18.3520 ms`** med (`54.5 steps/s`, `0.00 allocs/step`, hash `492829AFE92347B2` — bitwise exact)

*Observation:* At `T=1`, periodic Morton Z-sorting delivers a clean `1.19×` speedup on 16k shuffled particles. At `T=8`, the single-threaded Morton radix-sort step on frame 16 adds ~3.8 ms to the 16-frame median; parallelizing the Morton radix sort (or increasing `mortonSortInterval` at high thread counts) is logged as a new open question.

---

## 4. Cartograph Reuse & Extraction Audit

- **Searched:** `.cartograph/library/universal/` and installed `cg/` widgets prior to implementation.
- **Reused:** `cg/universal_featherstone_aba_nim`, `cg/universal_fluid_coupling3d_nim`, `cg/universal_pbf_fluid3d_nim`, `cg/universal_morton3d_nim`, `cg/universal_dynamic_bvh3d_nim`, `cg/universal_gjk_epa3d_nim`, `cg/universal_forkjoin_pool_nim`, `cg/universal_fp_state_hasher_nim`, `cg/universal_radix_sort64_nim`.
- **Upgraded, Validated & Checked In:**
  1. `universal-featherstone-aba-nim` **`v1.0.0 -> v1.1.0`**: Added `AbaRk4Scratch[T]`, `ensureRk4Scratch`, `stepRk4ZeroAlloc` + bitwise-exact test. `cartograph validate` passed; `cartograph checkin` succeeded.
  2. `universal-fluid-coupling3d-nim` **`v1.0.0 -> v1.1.0`**: Added Akinci (2013) `evalCohesionC`, `evalAdhesionA`, and passive Monaghan–Cleary `computeBoundaryViscosityImpulse` + conservation/passivity tests. `cartograph validate` passed; `cartograph checkin` succeeded.

---

## 5. Newly Discovered Open Questions
1. **Parallel Morton Z-sort for high thread counts (`T=8`) at 16k–32k particles:** Single-threaded Morton radix sort on frame 16 erodes the `T=8` locality gain at `mortonSortInterval = 16` (`14.59 ms` vs `18.35 ms`). A parallel histogram-based radix sort or adaptive `mortonSortInterval` should recover the full locality win at `T=8`.
2. **Rigid–Articulation multi-contact warm-starting & persistent manifold cache:** Currently `MultiPhysicsCoupler` solves direct Rigid–Articulation contacts per substep without cross-step warm starting; heavy stacked/resting rigid-on-articulation scenes would benefit from a sorted-merge contact cache analogous to `PhysicsWorld`.
3. **Soft–Articulation direct contact & Multi-fluid / multiphase (miscible/immiscible density ratios):** Next natural multi-physics expansion once Slice 16 settles.
