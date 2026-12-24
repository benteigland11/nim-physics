# Build Slice 43 — Small-Body CCD Tunneling Fix & 8-Thread Scaling Recovery

- **Cycle:** 171 (Slot 3 — Build Wake, Odd Hardening & Usability Track)
- **Date:** 2026-12-24
- **Hardening Backlog Item Closed:** Item #3 (*Fix small-body CCD tunneling & 8-thread scaling regression*)
- **Preceding Research Notes:** `169-slice43-ccd-tunneling-and-8thread-scaling-audit.md`, `170-slice43-ccd-fix-and-8thread-pool-design.md`, `171-slice43-preflight-spec-freeze.md`

## 1. Summary of Changes

### 1.1 Cartograph Widgets Upgraded & Checked In
- **`universal-fork-join-pool-nim` v1.3.0** (`cg/universal_fork_join_pool_nim/`):
  - Added 64-byte cache-line padding (`CachePad = array[56, uint8]`) separating hot atomics (`arrived`, `sense`, `parked`, `epoch`, `stopFlag`, `parkedWorkers`, `doneWorkers`, `callerParked`, `nextIdx`).
  - Added injectable `YieldFn` and three-phase `spin -> yield -> park` synchronization in `SenseBarrier.wait`, `workerMain`, and `waitWorkersDone`.
  - Propagated `barrierMode` (`bmCond` / `bmSpinPark`) into `teamBarrier`.
  - Added `defaultPhysicsThreadCount()` helper (`countProcessors() - 1` when `>= 4` cores).
  - Validated with `cartograph validate` and checked in as v1.3.0.
- **`universal-rotational-ccd3d-nim` v1.1.0** (`cg/universal_rotational_ccd3d_nim/`):
  - Fixed `toiQApca` shallow-overlap & grazing-contact miss when `iter == 1` and `gjk.distance <= targetDist` by gating `toi = 0` on `vApca0 > T(0)` (approaching).
  - Validated with `cartograph validate` and checked in as v1.1.0.
- **Gate 4 Ledger:** Unchanged count (`39 total = 20 active src/ + 1 bench = 21 live-imported, 18 deferred`), both upgraded widgets live-imported.

### 1.2 Engine & Parallel Runtime (`src/nim_physics/`)
- **`src/nim_physics/parallel/pool.nim`:**
  - Re-exports `universal-fork-join-pool-nim` v1.3.0 with `osYieldThread` (`sched_yield` on POSIX, `SwitchToThread` on Windows) as default `yieldFn`.
  - Empirically tuned default `spinIters = 0, yieldIters = 48` when `osYieldThread` is active: on the 8-vCPU host, eliminating the unyielding `cpuRelax()` spin phase before `sched_yield()` prevents 7 waiting threads from starving a preempted 8th thread or prematurely parking on `pthread_cond_wait`, cutting `pool_micro` T=8 barrier latency from `33–44 us` to `4.5–8.1 us` and turning `soft_snh_cube(n=12)` T=8 from `2.60 ms` to `0.85–1.92 ms`.
- **`src/nim_physics/dynamics/solver.nim` & `solver_simd.nim`:**
  - Zeroed `normalImpulse` / `tImpulse1` / `tImpulse2` when `sep0 > T(0)` in `warmStartOneContact` and `warmStartColorChunkWide4` (and on the `enableWarmStarting == false` path via `resetContactImpulses` / `resetColorChunkWide4`), eliminating phantom negative suction impulses.
  - Tracked `totalNormalImpulse` across substeps for end-of-step restitution gating.
- **`src/nim_physics/collision/rotational_ccd.nim` & `src/nim_physics/dynamics/world.nim`:**
  - Applied `toiQApca` `iter == 1` approaching gate, `collideWithSpeculative` `f32` `absTol = 1e-5`, `evalOverlappingCcdHit` for `tsOverlapping` / `sep = 0` grazing / `f32` high-aspect-ratio GJK roundoff overlaps, and `isSensor` / `layersCollide` filtering in `runRotationalCcd`.
  - Skipped empty overflow/joint barriers in `substepTeamWorker`.
- **`src/nim_physics/soft/xpbd.nim`:**
  - Added fused single-`parallelTeam` `stepSoftBodyTetTeamWorker[T]` fast path for tet-only soft bodies, collapsing ~192 `parallelFor` wakeups/step into 1 `parallelTeam` epoch/step with 100% bitwise parity.

### 1.3 New Verification Suite (`tests/test_slice43_ccd_and_scaling.nim`)
- `SCALE-1`: `ForkJoinPool` v1.3.0 `bmSpinPark`/`bmCond`, `teamBarrier` propagation, `defaultPhysicsThreadCount()`, `0 B` steady-state allocations.
- `SCALE-2`: 8-thread scaling regression gate (`pool_micro`, 1,000-box pile, `soft_snh_cube`) + bitwise `S == T1 == T4 == T6 == T8`.
- `CCD-1` (`f32` & `f64`): 256-case multi-radius/speed/wall-thickness/restitution/warm-start/SolveOrder end-to-end `step()` sweep (`0 tunneled`, `0 deepPen > 2 cm`).
- `CCD-2` (`f32` & `f64`): 144-case shallow-overlap & grazing `sep in [-1e-3, +1e-3]` sweep (`0 tunneled`).
- `CCD-3` (`f32` & `f64`): Adversarial geometry (1 cm wall, 45° oblique, spinning blade, dyn-dyn, `ckTriMesh`/`ckHeightField`/`ckCompound`) & sensor/layer filtering.
- `CCD-4` (`f32` & `f64`): Bitwise `S == T1 == T4 == T8` determinism & `0 B` steady-state allocations.

## 2. Measured Verification Results

### 2.1 `nimble test`
- **44/44 test suites PASS (`650 [OK]`, `0 [FAILED]`).**
- `tests/test_slice43_ccd_and_scaling.nim` (debug via `nimble test`):
  - `SCALE-2`: `pool_micro T4=3.81us T8=10.96us (2.88x)`, `box_pile T4=24.48ms T8=22.31ms (0.91x)`, `soft_snh_cube(n=8) T4=11.74ms T8=10.38ms (0.88x)`, bitwise `S==T1==T4==T6==T8`.
  - `CCD-1`: `float32` `256/256` (`tunneled=0, deepPen=0, worstPen=0.000026m`); `float64` `256/256` (`tunneled=0, deepPen=0, worstPen=0.000000m`).
  - `CCD-2`: `float32` `144/144` (`tunneled=0`); `float64` `144/144` (`tunneled=0`).
  - `CCD-3` & `CCD-4`: PASS in both `float32` and `float64`.

### 2.2 `nimble bench` (`-d:release --mm:arc --validate-hashes`)
All rows passed bitwise hash validation across `T=1, 2, 4, 8`:

| Benchmark | T=1 (ms) | T=2 (ms) | T=4 (ms) | T=8 (ms) | Old T=8 (ms) | Hash |
| --- | ---: | ---: | ---: | ---: | ---: | --- |
| `single_island_pile_simd` (1,000 boxes) | 19.46 | 17.17 | 13.23 | **9.44** | 35.80 | `D86883ED9F649E1C` |
| `soft_snh_cube_n12_par` (8,640 tets) | 4.52 | 2.54 | 1.95 | **1.92** | 36.30 | `5AFCF8D0A8D4BF48` |
| `rigid_pyramids_8x6` | 1.70 | 1.06 | 0.68 | **0.47** | — | `860D461DBE5D8523` |
| `rigid_ragdolls_8x6` | 0.30 | 0.22 | 0.17 | **0.14** | — | `4EDD0A00E20F40DB` |
| `pbf_morton_mixed_16k_morton16_par` | 56.06 | 29.82 | 16.28 | **8.22** | — | `E2AF746DC384DC1A` |
| `pbf_morton_mixed_32k_morton16_par` | 131.24 | 78.70 | 37.92 | **19.58** | — | `CDA02167748CAB2C` |

### 2.3 `nimble examples` & `nimble verify_pkg`
- **`nimble examples`:** 6/6 PASS (`box_stack`, `cosserat_rod`, `falling_boxes`, `fluid_dam_break`, `mls_mpm_granular_coupling`, `ragdoll`).
- **`nimble verify_pkg`:** ALL 3 MODES PASS (`local`, `git-url`, `develop`; git status unchanged).

## 3. Next Focus
- **Cycle 172 (Slot 0 — Build Slice 44, Even Creative Physics Track):** Open next creative 3D physics exploration research cycle.
- **Cycle 176 (Slot 0 — Build Slice 45, Odd Hardening Track):** Hardening Backlog Item #4 (*External validation against published experimental datasets / reference engines & up-to-date `benchmarks/`*).
