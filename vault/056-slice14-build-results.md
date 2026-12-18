# 056 — Build Slice 14 Results: Layer 6 3D Particle Fluids (XPBD-PBF), Akinci Boundaries, Two-Way Rigid Coupling & Parallel CSR Determinism

**Cycle:** 55 (Slot 3 — Build Slice 14)
**Date:** 2026-12-18
**Status:** Complete — All 15/15 `nimble test` suites (`FLD-1 .. FLD-10` across `f32`/`f64`, Debug, Release `--mm:arc`, Release `--mm:orc`), `pbf_dam_break_1728` benchmark (`0.00 allocs/step`, `6.27×` f32 / `5.90×` f64 `T=8` speedup, bitwise-exact `T=1..8` hashes), and Cartograph `universal-pbf-fluid3d-nim` v1.0.0 validated & checked in.
**Pre-flight spec:** `055-slice14-preflight.md`

---

## 1. What Was Built

Implemented **Layer 6: 3D Particle Fluids** generically over `T: SomeFloat` (`float32` & `float64`), honoring all 10 integration traps from `055-slice14-preflight.md`:

- **`src/nim_physics/fluid/kernels.nim`**
  - `FluidKernelKind` (`fkWendlandC2` default, `fkCubicSpline`, `fkPoly6Spiky`), `FluidKernel[T]`, `initFluidKernel`, `evalW`, `evalGradW`, and `evalScorr`.
  - Precision-aware `normEps` (`1e-6` f32 / `1e-12` f64) guarding `1/r` in Cubic Spline and Spiky; Wendland C2 naturally singularity-free.
- **`src/nim_physics/fluid/boundary.nim`**
  - O(N) power-of-two spatial-hash `computeAkinciPsi` (stack-27 bucket deduplication) for Akinci et al. (2012) effective boundary mass $\Psi_b = \rho_0 / \sum_l W_{bl}$.
  - Deterministic 3D surface samplers: `sampleTankBoundary`, `sampleSphereBoundary` (Fibonacci sphere), `sampleBoxBoundary` (6-face grid), `sampleCapsuleBoundary`, `sampleConvexShapeBoundary`, `sampleCompoundBoundary` (union sampling for single combined $\Psi_b$ pass), and `sampleTriMeshBoundary`.
  - Clamped inset-$0.5\Delta x$ hydrodynamic-radius correction (`max(0.1 * spacing, ext - 0.5 * spacing)`).
- **`src/nim_physics/fluid/pbf_solver.nim`**
  - Power-of-two bitmask `FluidHashGrid[T]` with thread-safe **2-pass parallel CSR neighbor search** (`queryFluidNeighbors` / `queryFluidNeighborsParallel`, stack-allocated `array[27, int32]` bucket dedup, zero `seenStamp`).
  - Variational unilateral XPBD-PBF ($\lambda_b = 0$, zero warm-start) in **Jacobi** ($\omega = 0.50$, default, parallelizable) and opt-in serial **Gauss-Seidel** modes.
  - XSPH viscosity + volume-scaled Macklin & Müller (2013) vorticity confinement.
  - Zero-allocation steady-state `PbfScratch[T]` (`reserveFluidScratch`), bitwise-exact `step` / `stepParallel` (via `cg/universal_fork_join_pool_nim`), `fluidPressureAt`, and canonical `fluidStateHash` (via `determinism.nim` `StateHasher`).
- **`src/nim_physics/fluid/fluid_coupling.nim`**
  - `FluidRigidCoupler[T]` with generational `BodyHandle` bindings resolved live via `w.arena.denseIndex(h)` (swap-remove & `destroyBody` safe).
  - Exact generalized inverse mass $S_i$ including dynamic rigid-body linear & angular terms (stack-16 per-particle body accumulator, zero heap allocs).
  - Deterministic **canonical ascending-$i$ rigid impulse reduction** across `T = 1..8`, `btStatic` vs `{btKinematic, btDynamic}` partitioning, sleeping-island wake-up (`w.wakeIslandOf`), `updateWorldInertia()`, and pure-impulse `stepFluidWithWorld` / `stepFluidWithWorldParallel` (zero double-gravity when composed with `w.step`) + `stepFluidCoupledStandalone`.
- **`src/nim_physics.nim`**
  - Imported and exported `kernels, boundary, pbf_solver, fluid_coupling` with zero symbol collisions.
- **`tests/test_slice14_pbf_fluid.nim`** — Full `FLD-1 .. FLD-10` verification suite across `float32` and `float64`.
- **`benchmarks/bench_suite.nim`** — Added `pbf_dam_break_1728` (`12×12×12 = 1728` fluid particles + 2-layer static Akinci basin).

---

## 2. Exact Measured Test & Invariant Results (`FLD-1 .. FLD-10`)

Verified across **Debug (`nimble test`, 15/15 test suites PASS)**, **Release `--mm:arc -d:nimAllocStats` (PASS)**, and **Release `--mm:orc` (PASS)**:

| ID | Invariant | `float32` Measured | `float64` Measured | Gate | Status |
| :-: | :--- | :--- | :--- | :--- | :-: |
| **FLD-1** | 3D Kernel Normalization & FD Gradient | All 3 kernels pass (`intErr < 1e-4`, `fdRel < 1e-3`, `gradW(0)=0`) | All 3 kernels pass (`intErr < 1e-5`, `fdRel < 1e-6`, `gradW(0)=0`) | Exact | **PASS** |
| **FLD-2** | Akinci $\Psi_b$ PoU & Zero Pairing | `rho/rho0 = 1.0134` (`H=2.5dx`), `dMin/dx = 0.606`, `H_surf = 0.3065 m` (`2.15%`) | `rho/rho0 = 1.0134` (`H=2.5dx`), `dMin/dx = 0.545`, `H_surf = 0.3082 m` (`2.74%`) | `[0.98,1.02]`, `>0.50`, `<5%` | **PASS** |
| **FLD-3** | Hydrostatic Stevin's Law (`10×8×10`, layers 3..6) | `meanRelErr = 8.51%`, `dP/dy = -9769.8 Pa/m` (`0.41%` err) | `meanRelErr = 9.15%`, `dP/dy = -9830.1 Pa/m` (`0.20%` err) | `<12%`, `<6%` | **PASS** |
| **FLD-4** | 3D Martin & Moyce Dam-Break Surge Front | `maxRelErr = 4.66%`, `Z95/a = 3.40`, 0 wall escapes | `maxRelErr = 4.66%`, `Z95/a = 3.40`, 0 wall escapes | `<15%` | **PASS** |
| **FLD-5** | XSPH & Vorticity Confinement Stability | `vort=0: E=129.306J, Enst=1312.06` vs `vort=0.01: E=129.331J, Enst=1397.54` | `vort=0: E=129.307J, Enst=1311.48` vs `vort=0.01: E=129.331J, Enst=1397.56` | `Enst1 > Enst0`, bounded `E` | **PASS** |
| **FLD-6** | Zero-G Two-Way Momentum Conservation | `max|dP| = 1.075e-05` (`max|dL| = 8.812e-03`, `v.x = 0.233`, `|w| = 1.497`) | `max|dP| = 1.422e-14` (`max|dL| = 8.810e-03`, `v.x = 0.233`, `|w| = 1.497`) | `|dP| < 1e-4 / 1e-11` | **PASS** |
| **FLD-7** | Archimedes Buoyancy (`0.50 / 0.75 / 1.50`) | `43.1%` (`6.9%`), `71.4%` (`3.6%`), `100.0%` (`0.0%`) | `42.5%` (`7.5%`), `71.7%` (`3.3%`), `100.0%` (`0.0%`) | `+/- 8%` | **PASS** |
| **FLD-8** | `PhysicsWorld` Wake-Up, Kinematic, `destroyBody`, Zero Double-Gravity | Wake-up, `btKinematic`, `destroyBody`, `ckCompound`, `vFreeY = -2.452` vs `-2.453` | Wake-up, `btKinematic`, `destroyBody`, `ckCompound`, `vFreeY = -2.453` vs `-2.453` | All pass | **PASS** |
| **FLD-9** | Bitwise Determinism `T = 1, 2, 4, 8` (Pure & Coupled) | Pure `0x31077F9021211F25`, Coupled F `0x3A6FACE691074F93`, W `0x66DE8E3598ABA9A1` | Pure `0x72868687503CA28E`, Coupled F `0xC23F179AA45A5025`, W `0x0210B094D411B523` | Bitwise exact | **PASS** |
| **FLD-10** | Steady-State Zero Heap Allocations | `0` allocs over 10 steps (`0.00 allocs/step` in `bench_allocs`) | `0` allocs over 10 steps (`0.00 allocs/step` in `bench_allocs`) | `0.00 allocs/step` | **PASS** |

*(Note on FLD-6 angular momentum: per-iteration impulse torque sums to machine zero, while total `max|dL| = 8.81e-03` reflects the expected $O(\Delta t)$ symplectic Euler position-shift $(x_n - x^*) \times J$ documented in note `054`.)*

---

## 3. Exact Benchmark Measurements (`pbf_dam_break_1728`)

### Timing Run (`-d:release --mm:arc`, `--warmup=5 --frames=30 --validate-hashes`)

| Scene | Precision | Med (ms) | IQR (ms) | p95 (ms) | Steps/s | Speedup vs Serial | Hash |
| :--- | :---: | ---: | ---: | ---: | ---: | :---: | --- |
| `pbf_dam_break_1728 (T=1)` | `f32` | `22.0974` | `0.4626` | `22.3395` | `45.3` | `1.00×` | `C4F93D393F4976B2` |
| `pbf_dam_break_1728_par (T=1)` | `f32` | `22.0730` | `0.5798` | `22.5266` | `45.3` | `1.00×` | `C4F93D393F4976B2` |
| `pbf_dam_break_1728_par (T=2)` | `f32` | `11.8595` | `0.3561` | `11.9276` | `84.3` | `1.86×` | `C4F93D393F4976B2` |
| `pbf_dam_break_1728_par (T=4)` | `f32` | `6.1691` | `0.1701` | `6.8985` | `162.1` | `3.58×` | `C4F93D393F4976B2` |
| `pbf_dam_break_1728_par (T=8)` | `f32` | `3.5265` | `0.0910` | `5.9228` | `283.6` | **`6.27×`** | `C4F93D393F4976B2` |
| `pbf_dam_break_1728 (T=1)` | `f64` | `22.0847` | `0.6196` | `22.7887` | `45.3` | `1.00×` | `5982300E9347353A` |
| `pbf_dam_break_1728_par (T=1)` | `f64` | `22.0636` | `0.6345` | `22.2397` | `45.3` | `1.00×` | `5982300E9347353A` |
| `pbf_dam_break_1728_par (T=2)` | `f64` | `11.9695` | `0.3171` | `12.0879` | `83.5` | `1.85×` | `5982300E9347353A` |
| `pbf_dam_break_1728_par (T=4)` | `f64` | `6.2920` | `0.1947` | `6.7794` | `158.9` | `3.51×` | `5982300E9347353A` |
| `pbf_dam_break_1728_par (T=8)` | `f64` | `3.7405` | `0.5032` | `4.4457` | `267.3` | **`5.90×`** | `5982300E9347353A` |

### Allocation Audit (`-d:release -d:nimAllocStats --mm:arc`, `--alloc-audit --warmup=5 --frames=20 --validate-hashes`)
- **`0.00 allocs/step`** across all 10 rows (`f32` hash `1CA1546A1C71CB78`, `f64` hash `C874F8F588C8AC50`, 100% bitwise match across serial + `T=1, 2, 4, 8`).

---

## 4. Cartograph Audit

- **Searched `.cartograph/library/`** (27 `universal-*-nim` widgets present): confirmed no existing fluid/SPH/PBF widget before coding.
- **Reused directly (already installed in `cg/`):**
  - `universal-fork-join-pool-nim` (via `src/nim_physics/parallel/pool.nim`) — parallel 2-pass CSR neighbor search and parallel Jacobi XPBD-PBF / XSPH / vorticity passes.
  - `universal-bench-stats-nim` (via `benchmarks/bench_harness.nim` & `tests/test_slice14_pbf_fluid.nim`) — `computeBenchStats` and `measureAllocDelta`.
  - `universal-fp-state-hash-nim` (via `benchmarks/bench_harness.nim`) — canonical state hashing infrastructure.
- **Evaluated & honestly NOT reused:**
  - `universal-spatial-hash3d-nim` — uses non-power-of-two `mod`, mutable `seenStamp` (not thread-safe for `parallelFor`), and lacks cross-set CSR queries.
- **Extracted, Validated & Checked In:**
  - **`universal-pbf-fluid3d-nim` v1.0.0** (`cg/universal_pbf_fluid3d_nim/`): pure, self-contained generic `T: SomeFloat` 3D XPBD-PBF library (zero raw pointers, zero external widget imports, unit tests + offline dam-break example). Passed `cartograph validate` cleanly and registered via `cartograph checkin`.

---

## 5. Open Questions & Next Architectural Bottlenecks (Cycle 56+)

1. **Morton Z-order particle re-sorting (`universal-radix-sort64-nim`)**: For larger fluid scenes (`N >= 8,192` particles) after turbulent mixing, periodic Morton Z-order re-sorting of `pos`/`vel` every 4–8 steps will improve L1/L2 cache locality during CSR neighbor queries and Pass A/B.
2. **Fluid–Soft Body & Fluid–Articulation Coupling**: Extending `FluidRigidCoupler` (or adding `FluidSoftCoupler`) to couple Akinci boundary particles sampled on deformable meshes and Featherstone articulated links (`Articulation[T]`).
3. **Debug-mode test runtime**: `FLD-3` (180 frames × 24 GS iters) and `FLD-7` (180 frames × 3 densities) run in ~34 s in Release but ~3.5 min in Debug `nimble test`; optional `-d:release` test task or adaptive debug-mode iteration counts could keep full `nimble test` fast.
