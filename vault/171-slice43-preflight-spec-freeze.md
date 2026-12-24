# Note 171 — Build Slice 43 Pre-Flight Spec Freeze (Cycle 170, Slot 2): CCD Edge-Case Hardening, ForkJoinPool v1.3.0 Parameter Freeze & Test Gate Blueprint

- **Cycle:** 170 (Slot 2 — Pre-Flight Spec Freeze before Build Slice 43)
- **Track:** Odd Build Slice (Hardening, Usability, Performance & External Validation — Backlog Item 3)
- **Date:** 2026-12-24
- **Builds on:** Note 169 (root-cause audit), Note 170 (Box2D v3 / Jolt / ForkJoinPool v1.3.0 synthesis)

---

## 1. Executive Summary

All open Slot 2 pre-flight audits were executed against live copies of `src/nim_physics` and `cg/universal_fork_join_pool_nim` in `/tmp/cycle170_work`, uncovering **three additional CCD edge-case defects** that would have survived the Note 170 patch alone, and freezing the exact `ForkJoinPool` v1.3.0 spin/yield budget:

1. **CCD Edge-Case Audit & Complete 0-Tunneling Fix:**
   - **Defect A (`enableWarmStarting == false` substep impulse carryover):** Skipping `warmStart` while leaving `normalImpulse > 0` from substep `s - 1` re-introduces phantom suction in substep `s` (degrading `f32` `worstPen` from `0.000016 m` to `0.000022 m` and worsening overlap tunneling from `63` to `84` in `f64`). Adding `resetContactImpulses` / `resetColorChunkWide4` on the `else:` branch of `if w.cfg.enableWarmStarting:` (preserving `totalNormalImpulse`) restores exact parity with `enableWarmStarting = true`.
   - **Defect B (`tsOverlapping` + `sep = 0` grazing dead zone):** Fast bodies starting at `sep ∈ [-1e-3, +1e-6]` approaching a thin wall at `60–300 m/s` caused `toiQApca` to return `tsOverlapping`, which `evalCcdPair` ignored; TGS_Soft's 30 Hz spring (`mCoeff < 1`) then compressed `0.36–5.00 m` straight through the wall (**63/144 tunneled in `f64`**, **74/144 tunneled in `f32`**). Moreover, at `sep = 0` (`f64`) or `+1e-6` (`f32`), `collideShapes` returned `count = 0` while `gjkClosestShapes` returned `intersecting = true`, creating a zero-contact dead zone. Adding `evalOverlappingCcdHit` (using `collideWithSpeculative(..., T(1e-3))` + `-relDisp * 1e-3` grazing normal backup) drove `f64` overlap tunneling from **63 -> 0/144**.
   - **Defect C (`float32` high-aspect-ratio GJK roundoff normal):** On a `0.01 × 10 × 10 m` thin wall vs `r = 0.05 m` sphere overlapping by `1e-4..1e-3 m` in `float32`, `gjkClosestDirect` had a `2.4e-5..1.2e-4` Y/Z roundoff residual (`n = (0.002, 0.707, 0.707)`), causing `toiQApca` to exit at `iter == 1` with `tsSeparated` (**4/144 tunneled in `f32`**). Checking `if r.status == tsSeparated and r.iterations == 1` with exact `collideShapes(...).count > 0` -> `evalOverlappingCcdHit` eliminated the remaining 4 `f32` tunnels: **0/1,920 tunneled** across all `f64`/`f32`, `warm=true`/`false`, `soCanonical`/`soColoredSimd`, and `sep ∈ [-1e-3, +1e-3]` sweeps.
2. **`ForkJoinPool` v1.3.0 Parameter Freeze & Zero-Allocation Verification:**
   - Swept `spinIters ∈ {64, 128, 256, 512}` × `yieldIters ∈ {4, 8, 16}` on live 8-core Xeon (`-d:release --mm:arc --threads:on --passC:-ffp-contract=off`).
   - **Frozen default:** `spinIters = 256, yieldIters = 16` (Pareto optimal: `pool_micro` `T4=2.84 µs, T6=2.58 µs, T8=2.87 µs`; `settled_1000_box_pile` uncontended `T4=6.72 ms, T6=5.52 ms, T8=5.07 ms`, 1-hog contended `T4=7.38 ms, T6=5.87 ms, T8=5.45 ms` — **`T=8` now strictly faster than `T=6` and `T=4` under both uncontended and contended load**, `hashOK = true`).
   - **Zero allocations verified:** `deltaOccupiedMem = 0 B` over 500 steady-state epochs under **both `--mm:arc` and `--mm:orc`**.
   - **Zero regression verified:** `test_slice13_rotational_ccd` (**20/20 `[OK]`**, bitwise `S==T1..T8`) and `test_slice8_parallel_and_stack_epa` (**14/14 `[OK]`**, bitwise `S==T1..T8`, `allocs=0`) both pass with the full combined patch.

---

## 2. Measured Pre-Flight Verification Tables

### 2.1 CCD Adversarial & Shallow-Overlap Sweep (`dt = 1/60 s`, 5 steps, `v ∈ {20, 60, 150, 300} m/s`)

| Sweep | Precision | `enableWarmStarting` | `SolveOrder` | Cases | Before Fix (Tunneled) | **Frozen Spec (Tunneled)** | Deep Pen (`> 2 cm`) | Worst Pen (m) |
|---|---|---|---|---:|---:|---:|---:|---:|
| Multi-radius/speed | `f64` | `true` / `false` | `soCanonical` & `soColoredSimd` | 672 | 72/228 (base) | **0** | **0** | `0.000000` |
| Multi-radius/speed | `f32` | `true` / `false` | `soCanonical` & `soColoredSimd` | 672 | 0 (12 deep) | **0** | **0** | `0.000016` |
| Shallow overlap (`sep ∈ [-1e-3, +1e-3]`) | `f64` | `true` | `soCanonical` | 144 | 63 (Note 170) | **0** | 9* | `0.045452`* |
| Shallow overlap (`sep ∈ [-1e-3, +1e-3]`) | `f64` | `false` | `soCanonical` | 144 | 84 (Note 170) | **0** | 9* | `0.045452`* |
| Shallow overlap (`sep ∈ [-1e-3, +1e-3]`) | `f32` | `true` | `soCanonical` | 144 | 74 (Note 170) | **0** | 11* | `0.051331`* |
| Shallow overlap (`sep ∈ [-1e-3, +1e-3]`) | `f32` | `false` | `soCanonical` | 144 | 93 (Note 170) | **0** | 11* | `0.051331`* |

**Note:* The `0.045–0.051 m` transient penetration occurs solely on `r = 0.10 m, v = 60 m/s` where the 30 Hz TGS_Soft spring compresses `< 0.5 * r` (below the CCD trigger ratio) and rebounds cleanly (`vx = -30 m/s`) with zero tunneling.

### 2.2 `ForkJoinPool` v1.3.0 `spinIters × yieldIters` Sensitivity Sweep (8-core Xeon, `f32`, `-d:release --mm:arc --threads:on --passC:-ffp-contract=off`)

| `spinIters` | `yieldIters` | `pool_micro` `T4 / T6 / T8` (µs) | `1000_box_pile` uncont `T4 / T6 / T8` (ms) | `1000_box_pile` 1-hog `T4 / T6 / T8` (ms) | Bitwise Hash |
|---:|---:|---|---|---|---|
| 64 | 16 | `2.74 / 2.79 / 4.47` | `6.62 / 5.55 / 5.42` | — | `OK` |
| 128 | 8 | `2.97 / 2.70 / 2.77` | `7.69 / 5.88 / 5.51` | — | `OK` |
| 128 | 16 | `2.80 / 2.75 / 2.80` | `7.32 / 6.14 / 5.32` | `7.30 / 5.82 / 5.37` | `OK` |
| **256** | **16** | **`2.84 / 2.58 / 2.87`** | **`6.72 / 5.52 / 5.07`** | **`7.38 / 5.87 / 5.45`** | **`OK`** |
| 512 | 16 | `2.80 / 2.64 / 2.72` | `6.63 / 5.80 / 5.19` | `7.39 / 5.96 / 5.49` | `OK` |

- **Steady-State Allocation Check (500 epochs, `T=4`):** `--mm:arc` = **`0 B`**, `--mm:orc` = **`0 B`**.

---

## 3. Frozen Build Slice 43 Module & Cartograph Spec (For Cycle 171, Slot 3)

### 3.1 Cartograph Widget Upgrades (Validate & Check In First)
1. **`universal-fork-join-pool-nim` (v1.2.0 -> v1.3.0):**
   - Live-imported by `src/nim_physics/parallel/pool.nim`.
   - Add 64 B `CachePad = array[56, uint8]` separating every hot atomic in `PoolState` (`epoch`, `stopFlag`, `parkedWorkers`, `doneWorkers`, `callerParked`, `nextIdx`) and `SenseBarrierState` (`arrived`, `sense`, `parked`).
   - Replace unyielding `cpuRelax()` spin loops with three-phase `cpuRelax(spinIters) -> yieldThread(yieldIters) -> condvar park` (`sched_yield` on POSIX, `SwitchToThread` on Windows, `cpuRelax` fallback).
   - Frozen defaults: `spinIters: int = 256`, `yieldIters: int = 16`.
   - Propagate `pool.state.barrierMode` (including `bmCond`), `spinIters`, and `yieldIters` into `teamBarrier(pool, spinIters = -1, yieldIters = -1)` (`-1` inherits pool settings).
   - Export `defaultPhysicsThreadCount*(): int` (`if n >= 4: n - 1 else: max(1, n)`), while keeping `initForkJoinPool(numThreads = 0)` = `max(1, countProcessors())` and explicit `numThreads = N` strictly honored.
   - Update widget tests & example, run `cartograph validate cg/universal_fork_join_pool_nim`, and `cartograph checkin`.
2. **`universal-rotational-ccd3d-nim` (v1.0.0 -> v1.1.0):**
   - Add the `iter == 1` `not gjk.intersecting and gjk.distance <= targetDist` approaching-velocity gate (`vApca0 <= T(0) -> tsSeparated`, else `tsHit, toi = T(0)`) to `toiQApca`.
   - Add unit tests for touching-approaching (`tsHit, toi = 0`) vs touching-separating (`tsSeparated`), run `cartograph validate`, and `cartograph checkin`.
   - Mirror the exact gate in `src/nim_physics/collision/rotational_ccd.nim` (remains in deferred shadow ledger due to `shapes.nim` divergence).

### 3.2 Engine Source Changes (`src/nim_physics/`)
1. **`src/nim_physics/dynamics/solver.nim` & `solver_simd.nim`:**
   - Add `totalNormalImpulse*: T` (`Float4[T]` in wide-4), updated via `max(totalNormalImpulse, newN)`, and gate `applyRestitutionOneContact` / `applyRestitutionColorChunkWide4` on `totalNormalImpulse > T(0)`.
   - Zero `normalImpulse`, `tImpulse1`, `tImpulse2` when `sep0 > T(0)` in `warmStartOneContact` and write masked impulses back in `warmStartColorChunkWide4`.
   - Export `resetContactImpulsesOne` / `resetContactImpulses` / `resetColorChunkWide4` and invoke them on the `else:` branch of `if w.cfg.enableWarmStarting:` across all 5 solver loops in `world.nim` (`soCanonical` serial/parallel, `soColoredScalar` serial, `soColoredSimd` serial, `substepTeamWorker`, `islandTaskWorker`).
2. **`src/nim_physics/dynamics/world.nim`:**
   - `evalOverlappingCcdHit[T]`: handles `tsOverlapping` (via `collideWithSpeculative(..., T(1e-3))` + `-relDisp * 1e-3` grazing normal backup) and `f32` `tsSeparated and r.iterations == 1` when `collideShapes(...).count > 0`, wired into `evalCcdPair` (convex-vs-convex and convex-vs-compound).
   - Remove `and (tStart > T(0) or r.toi > T(0))` from `evalCcdPair`, `evalCcdConvexVsTriMesh`, `evalCcdConvexVsHeightField`.
   - `collideWithSpeculative`: pass `absTol = (when sizeof(T) == 4: T(1e-5) else: T(1e-8))` to `gjkClosestShapes`.
   - `runRotationalCcd` Stage 2: filter out `isSensor` and `not layersCollide(...)` pairs.
   - `defaultParallelWorldConfig`: set `substepBarrierSpinIters: -1` (inherit pool's frozen `256/16` budget).
   - `substepTeamWorker`: guard the 3 serial-tail `bar[].wait(sense)` calls with `let hasSerialTail = ovLen > 0 or w[].joints.len > 0` (saving 12 barriers/step on pure-contact scenes).
3. **`src/nim_physics/soft/xpbd.nim`:**
   - Add fused single-`parallelTeam` `stepSoftBodyTetTeamWorker[T]` fast path when `pool.threadCount() > 1 and sb.tets.len > 0 and sb.edges.len == 0 and sb.hinges.len == 0 and sb.lra.len == 0 and not doSelf and not doSweptCcd`, reducing ~192 `parallelFor` wakeups/step to 1 `parallelTeam` epoch/step with 100% bitwise parity.

### 3.3 Frozen Verification Suite (`tests/test_slice43_ccd_and_scaling.nim`) & Benchmark Update
1. **`CCD-1` (Multi-Radius/Speed End-to-End `step()` Sweep):** `r ∈ {0.02, 0.05, 0.10, 0.25} m` × `v ∈ {20, 60, 150, 300} m/s` × `wt ∈ {0.01, 0.10} m` × `e ∈ {0.0, 0.5}` × `warm ∈ {true, false}` × `{soCanonical, soColoredSimd}` in `f64` & `f32`: **0 tunneled, 0 deep pen (`> 2 cm`)**.
2. **`CCD-2` (Shallow-Overlap & Grazing `sep ∈ [-1e-3, +1e-3]` Sweep):** `f64` & `f32`, `warm ∈ {true, false}`: **0 tunneled**.
3. **`CCD-3` (Adversarial Geometry & Filtering):** 1 cm thin wall, oblique 45° impact, fast-rotating blade, dynamic-vs-dynamic head-on, `ckTriMesh`/`ckHeightField`/`ckCompound`, sensor pass-through (`isSensor = true`), and collision-layer mask exclusion (`layersCollide == false`).
4. **`CCD-4` (Determinism & Zero Alloc):** Bitwise `S == T1 == T4 == T8` and `0 B` steady-state allocations.
5. **`SCALE-1` (`ForkJoinPool` v1.3.0 Unit & Mode Tests):** `bmSpinPark` and `bmCond` (including `teamBarrier` propagation), `defaultPhysicsThreadCount()`, `0 B` steady-state allocs under `--mm:arc` and `--mm:orc`.
6. **`SCALE-2` (8-Thread Scaling Regression Gate):** Verify `T=8` latency on `pool_micro`, `settled_1000_box_pile`, and `soft_snh_cube_n12` stays within `<= 1.25×` of `T=4` (no convoy collapse) and produces bitwise-identical hashes across `S == T1 == T4 == T6 == T8`.
7. **Full Gates:** All `nimble test` suites PASS, `nimble examples` PASS, `nimble verify_pkg` PASS across all 3 install modes, and update `benchmarks/bench_physics.nim` (if needed) to log `T=1,2,4,6,8` scaling clearly.
