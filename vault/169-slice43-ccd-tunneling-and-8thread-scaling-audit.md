# Note 169 — Build Slice 43 Research Part A (Cycle 168, Slot 0): Small-Body CCD Tunneling & 8-Thread Scaling Regression Root-Cause Audit

**Track:** Odd Hardening & Usability Backlog — Item #3 (Build Slice 43)  
**Cycle / Slot:** Cycle 168 (Slot 0 — Research & Empirical Root-Cause Diagnosis)  
**Target Build:** Slice 43 (Cycles 168–171)  
**Environment:** Nim 2.4.4, Linux amd64, 8 physical Intel Xeon cores (1 thread/core, 1 NUMA node, 320 MiB L3, `Cpus_allowed_list: 0-7`, no cgroup CPU quota)

---

## 1. Executive Summary

Both regressions queued in Hardening Backlog Item #3 were **reproduced empirically** on the current `main` tree (post-Slice 42, commit `81bef51`) and traced to exact, verifiable root causes:

1. **Small-Body CCD Tunneling** (`f64`: **72 / 228** adversarial cases tunneled and **78 / 228** suffered deep penetration across `r ∈ {0.02, 0.05, 0.10, 0.25, 0.50} m`, `v ∈ {20, 60, 120, 300} m/s`, `e ∈ {0.0, 0.5, 0.9}`, `x0 ∈ {-2.0, -1.0, -0.5, -0.25, -0.15}` vs a `0.10 m` static wall `[-0.05, +0.05]`):
   - **Root Cause 1A — Phantom Warm-Start Suction Impulse (`solver.nim:195-197`, `solver_simd.nim:196-200`):** When `c.points[pi].sep0 > T(0)` (speculative contact), `warmStartOneContact` and `warmStartColorChunkWide4` skip applying the cached `normalImpulse`/`tImpulse1`/`tImpulse2` to body velocities **without zeroing those stored impulse fields**. On the very next line, `solveOneContact` computes `deltaN = max(oldN + dLambdaN, 0) - oldN`, where `oldN` is the large phantom impulse from the prior frame (e.g. `+60.0` or `+120.0 N·s`) that was never applied to the body. Any negative `dLambdaN` (separating rebound `vn > 0`, speculative `bias = sep / h > 0`, or soft damping `-iCoeff * oldN`) yields a **large negative (attractive) impulse `deltaN < 0`**, catapulting rebounding or resting spheres straight **into and through** thin walls!
   - **Root Cause 1B — Zero-TOI Rejection in `evalCcdPair` (`world.nim:1938` and terrain/compound siblings):** After Step 1's `toiQApca` clamps a body to `gap = targetDist * 0.5 = 5e-5 m` from a wall, Step 2's `toiQApca` sees `gjk.distance <= targetDist (1e-4)` at `t = 0` (`iter = 1`) and returns `status = tsHit, toi = T(0)`. `evalCcdPair` filters with `if r.status == tsHit and (tStart > T(0) or r.toi > T(0)):`, silently discarding **every** `toi == 0` hit even when the body is approaching the wall at 60–300 m/s!
   - **Root Cause 1C — `collideWithSpeculative` `f32` dead-zone & `DEEP_PEN` / sensor-layer audit:** In `world.nim:903`, `f32` accidentally escaped tunneling on Step 2 only because `gjkClosestShapes` returned `intersecting = true` at `sep = 5e-5 m` (within `f32` GJK `aTol`), causing `collideWithSpeculative` to drop the contact (`nC = 0`). Meanwhile, `r = 0.25 m, v = 20 m/s` exhibited `6.4 cm` deep penetration in both `f32` and `f64` (`maxX = -0.2358` vs face `-0.300`), and `runRotationalCcd` must also be audited for Slice 41's `isSensor` / `layersCollide` rules.

2. **8-Thread Scaling Regression** (reproduced to the millisecond):
   - **Uncontended `bench_suite.nim` (`-d:release --mm:arc --threads:on`):** `soft_snh_cube_n12_par (f32)` median scales `4.52 -> 3.77 -> 2.32 -> 1.64 ms`, but **p95/p99 spikes 5.6× at `T=8`** (`2.36 / 2.37 ms` at `T=4` -> `10.79 / 13.23 ms` at `T=8`). Raw `ForkJoinPool.parallelFor` microbenchmark jumps `2.4×` from `T=6` (`3.29 µs/epoch`) to `T=8` (`7.88 µs/epoch`).
   - **Under 1 background CPU thread (7 free cores out of 8 — realistic shared-host condition when `T == nproc`):**
     - `soft_snh_cube_n12` (`SpinPark(10000)`): `T=4: 2.51 ms`, `T=6: 2.24 ms`, **`T=8: 34.39 ms` (max `42.58 ms`, 15× collapse)** — matches reported `2.4 ms -> 36.3 ms`.
     - `settled_1000_box_pile` (5,224 contacts, `soColoredSimd`, `SpinPark(10000)`): `T=4: 18.48 ms`, `T=6: 15.01 ms`, **`T=8: 40.88 ms` (max `46.19 ms`)** — matches reported `14.0 ms -> 35.8 ms`.
     - Lowering `spinIters` `10_000 -> 500` on `soft_snh_cube_n12` immediately dropped contended `T=8` from **`34.39 ms -> 5.95 ms`** (5.8× recovery).
     - Even with `pool = bmCond`, `settled_1000_box_pile` still collapsed to `36.22 ms` at `T=8` because `world.nim:4554` drives `~192` `SenseBarrier` waits/step with hardcoded `substepBarrierSpinIters = 2_000` regardless of `bmCond`.
   - **Root Causes 2A/2B/2C:** (2A) Unyielding `cpuRelax()` spin loops (`10_000` iters ≈ `0.5 ms` on Xeon `pause`, `2_000` iters ≈ `0.1 ms` in `SenseBarrier`) with no `sched_yield()` middle backoff -> Linux CFS starvation & mutex/futex convoy whenever `T >= free_cores`; (2B) **Cache-line false sharing** in `PoolState` (all 6 hot atomics on one 64 B line) and `SenseBarrierState` (all 3 atomics on one 64 B line); (2C) High barrier/epoch frequency (`~100` `parallelFor` epochs/step in `xpbd.nim`, `~192` all-thread `SenseBarrier` waits/step in `world.nim` including tiny color buckets).

---

## 2. Detailed Evidence — Small-Body CCD Tunneling

### 2.1 Reproduction Data (228-Case Adversarial Sweep)
Setup: static wall box `halfExtents = (0.05, 5, 5)` at `x = 0` (spans `[-0.05, +0.05]`), dynamic sphere `mass = 1.0`, `gravity = 0`, `ccdEnabled = true`, `dt = 1/60 s`, 15 steps, sweeping `r ∈ {0.02, 0.05, 0.10, 0.25, 0.50}`, `spd ∈ {20, 60, 120, 300}`, `e ∈ {0.0, 0.5, 0.9}`, `x0 ∈ {-2.0, -1.0, -0.5, -0.25, -0.15}`:

| Precision | Total Cases | Tunneled (`x > +0.05`) | Deep Pen (`> 2 cm` past face) |
|---|---:|---:|---:|
| `float64` | 228 | **72** | **78** |
| `float32` | 228 | 0 | 12 |

### 2.2 Step-by-Step Forensic Trace (`r = 0.05 m`, `spd = 60 m/s`, `x0 = -0.50`)

| Case | Step | `pos.x` (m) | `vx` (m/s) | `nC` | `sep0` | `nImp` | `ccdClamped` | `toi` |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `f64, e=0.0` | 1 | `-0.100050` | `+0.000` | 1 | `+0.400000` | `+60.000` | 1 | `0.73329` |
| `f64, e=0.0` | **2** | **`+0.112407`** | `-0.000` | 1 | `+0.000050` | `+60.000` | **0** | **`1.00000`** |
| `f64, e=0.5` | 1 | `-0.100050` | `-30.000` | 1 | `+0.400000` | `+60.000` | 1 | `0.73329` |
| `f64, e=0.5` | **2** | **`-0.029161`** | `-0.000` | 1 | `+0.000050` | `+30.000` | **0** | **`1.00000`** |
| `f32, e=0.5` | 1 | `-0.100050` | `-29.999` | 1 | `+0.400002` | `+59.999` | 1 | `0.73328` |
| `f32, e=0.5` | 2 | `-0.600031` | `-29.999` | **0** | — | — | 0 | `1.00000` |

**Mechanism of Failure:**
1. On Step 1 (`f64, e=0.0`), speculative narrowphase creates a contact (`n = (-1, 0, 0)`, `sep0 = +0.40`), solver accumulates `normalImpulse = +60.0`, CCD clamps the sphere to `x = -0.100050` (`gap = 5e-5 m`), and `ContactCache` saves `normalImpulse = +60.0`.
2. On Step 2, narrowphase creates a speculative contact with `sep0 = +0.000050 > 0`, and `transferWarmStart` copies `normalImpulse = +60.0` into `c.points[0].normalImpulse`.
3. `warmStartOneContact` (`solver.nim:196`) executes `if c.points[pi].sep0 > T(0): continue` — **leaving `normalImpulse = +60.0` intact** even though `0` impulse was applied to velocity! (The identical bug exists in `warmStartColorChunkWide4`, `solver_simd.nim:196-200`.)
4. `solveOneContact` then computes `deltaN = max(oldN + dLambdaN, 0) - oldN < 0` (negative because `dLambdaN < 0`), applying `pN = n * deltaN = (-1,0,0) * (-60) = (+60, 0, 0)` — **a +60 N·s suction impulse straight into the wall!**
5. Now moving `+0.212 m` straight through the wall from `x = -0.100050` to `+0.112407`, `runRotationalCcd` triggers (`ccdTrig=1, ccdPairs=1`), calls `toiQApca`, which sees `gjk.distance = 5e-5 <= targetDist (1e-4)` on `iter = 1` and returns `tsHit, toi = 0.0`. `evalCcdPair` (`world.nim:1938`) rejects it because `r.toi > T(0)` is false, letting the sphere tunnel cleanly through the wall!

### 2.3 Literature & Reference Engine Check
- **Box2D v3 (Catto 2024, `b2WarmStartContacts`):** Speculative contacts (`separation > 0`) never warm-start AND explicitly zero cached impulses on speculative transfer so `normalImpulse` always reflects the exact impulse already applied to the velocity state. Furthermore, Box2D v3 runs `warmStartContacts` **once per step (substep 0)** or resets impulses cleanly — Slot 1 will audit our substep-loop warm-start call (`world.nim:3879`) to verify whether repeated warm-starting on substeps `1..substeps-1` is also causing the `r=0.25, v=20 m/s` deep penetration!
- **Jolt Physics (Rouwé 2022, `CastShape` / LinearCast CCD) & Bullet (`btContinuousConvexCollision`):** A `toi == 0` contact within skin/target tolerance is **not** discarded unconditionally; it is tested against the approaching relative velocity `dot(vRel, normal) < 0` (or `dot(mA.disp - mB.disp, normal) > 0`) so touching bodies moving *into* a thin barrier are clamped at `toi = 0` and receive the impact impulse, while separating or tangentially sliding bodies are allowed to move freely.

---

## 3. Detailed Evidence — 8-Thread Scaling Regression

### 3.1 Empirical Benchmarks (8 Physical Xeon Cores, `-d:release --mm:arc --threads:on`)

**Uncontended (`bench_suite.nim`, `--warmup=3 --frames=15`):**
- `rigid_ragdolls_8x6 (f64)`: `T=1: 0.205 ms`, `T=2: 0.134 ms`, `T=4: 0.084 ms`, `T=8: 0.058 ms` (scales cleanly: `3.5×`, low barrier count).
- `soft_snh_cube_n12_par (f32)`: `T=4: med=2.32 ms, p95=2.36 ms, p99=2.37 ms` -> `T=8: med=1.64 ms, p95=10.79 ms, p99=13.23 ms` (**5.6× p99 tail spike**).
- `pool_micro` (200 epochs, 1024 items, chunk 32): `T=1: 0.70 µs`, `T=2: 2.56 µs`, `T=4: 2.90 µs`, `T=6: 3.29 µs`, **`T=8: 7.88 µs` (2.4× jump)**.

**Contended (1 background CPU thread -> 7 free cores on 8-core Xeon):**

| Scene & Mode | `T=1` med | `T=2` med | `T=4` med | `T=6` med | `T=8` med | `T=8` p95 | `T=8` max |
|---|---:|---:|---:|---:|---:|---:|---:|
| `soft_snh_cube_n12` `SpinPark(10000)` | 4.19 ms | 3.95 ms | 2.51 ms | 2.24 ms | **34.39 ms** | 38.85 ms | 42.58 ms |
| `soft_snh_cube_n12` `SpinPark(500)` | 4.19 ms | 4.00 ms | 2.69 ms | 2.32 ms | **5.95 ms** | 8.72 ms | 11.34 ms |
| `soft_snh_cube_n12` `bmCond` | 4.20 ms | 4.75 ms | 4.10 ms | 4.06 ms | 7.18 ms | 8.39 ms | 12.00 ms |
| `1000_box_pile` `SpinPark(10000)` | 35.14 ms | 26.66 ms | 18.48 ms | 15.01 ms | **40.88 ms** | 45.10 ms | 46.19 ms |
| `1000_box_pile` `SpinPark(500)` | 34.47 ms | 25.75 ms | 18.30 ms | 15.26 ms | **36.18 ms** | 39.79 ms | 40.29 ms |
| `1000_box_pile` `bmCond` | 36.15 ms | 27.87 ms | 19.30 ms | 16.29 ms | **36.22 ms** | 41.13 ms | 41.17 ms |

### 3.2 Literature & Systems Engineering Analysis
- **Mellor-Crummey & Scott (1991)** & **Intel 64 Optimization Manual (Skylake+ `PAUSE` latency ~140 cycles):** `10_000` `cpuRelax()` iterations = ~`0.5 ms` of active spinning per wait, burning all remaining cores and starving any preempted peer on Linux CFS (convoy effect).
- **Three-Phase Adaptive Spin–Yield–Park Backoff** (cf. Go `runtime/lock_futex.go`, Rust `parking_lot` / Rayon, oneTBB, Jolt `JobSystemThreadPool`):
  1. **Phase 1 (Short `cpuRelax()` spin):** ~64–256 iterations (~3–12 µs) to catch uncontended L3 coherence arrivals at zero syscall cost.
  2. **Phase 2 (Cooperative yield):** ~4–16 calls to `sched_yield()` (POSIX) / `SwitchToThread()` (Win32) so a preempted peer on an oversubscribed core is rescheduled immediately instead of being starved.
  3. **Phase 3 (Park on condvar):** Sleep on condvar/futex, and record contention so adaptive spin budget decays when parking occurred on the prior epoch.
- **64-Byte Cache-Line Isolation:** Pad `epoch`, `doneWorkers`, `nextIdx`, `parkedWorkers`, `arrived`, `sense`, `parked` onto separate 64-byte cache lines in `PoolState` and `SenseBarrierState` to stop MESI invalidation ping-pong across all 8 cores.
- **Worker-Count Capping & Barrier Reduction:**
  - In `SenseBarrier` / `world.nim`: respect `bmCond` (zero-spin) when configured, and use the three-phase spin–yield–park backoff in `SenseBarrier.wait`.
  - In `xpbd.nim`: investigate fusing `stepSoftBodyParallel` per-substep color loops into a single `parallelTeam` epoch (eliminating ~100 `parallelFor` wakes/step) vs raising `minParallelBucket`.

---

## 4. Cartograph Audit & Slice 43 Upgrade Plan

- **Departments (`.cartograph/departments/`):** Only `woodworking` exists (no physics department).
- **Library (`.cartograph/library/universal/`):**
  - `universal-fork-join-pool-nim` **v1.2.0** — **already live-imported** by `src/nim_physics/parallel/pool.nim`. **Planned Slice 43 upgrade -> v1.3.0:** 64-byte cache-line padding for `PoolState` & `SenseBarrierState`, three-phase spin–yield–park backoff (POSIX `sched_yield` / fallback), `bmCond` propagation into `teamBarrier`, and adaptive spin decay under contention.
  - `universal-rotational-ccd3d-nim` **v1.0.0** — currently one of the 18 deferred shadow widgets (`src/nim_physics/collision/rotational_ccd.nim`). Slot 1 will audit whether `toiQApca` itself needs a `targetDist` / approaching-at-`t=0` refinement (v1.1.0) and whether `rotational_ccd.nim` can cleanly live-import it (or stay deferred if `shapes.nim` types diverge).
  - `universal-dynamic-bvh3d-nim`, `universal-static-bvh3d-nim`, `universal-thin-shell-ccd-nim` — inspected, no changes needed for Slice 43.

---

## 5. Slot 1 (Cycle 169) Action Plan

1. **CCD Deep Design & `/tmp` Verification Probes:**
   - Prototype fixing Root Causes 1A (`warmStartOneContact` + `warmStartColorChunkWide4` zeroing speculative impulses), 1B (`evalCcdPair` + terrain/compound `toi == 0` approaching-velocity gate), and 1C (`collideWithSpeculative` `f32` dead-zone + `runRotationalCcd` `isSensor`/`layersCollide` filter).
   - Audit `warmStartContacts` inside the TGS_Soft substep loop (`world.nim:3879`) and diagnose why `r = 0.25 m, v = 20 m/s` penetrated `6.4 cm`.
   - Run the full 228-case adversarial sweep + rotating/oblique/dynamic-vs-dynamic/terrain/compound CCD sweeps in both `f64` and `f32` (`0 / 228` tunneling target, bitwise `S == T1 == T4 == T8`, `0 B` steady-state allocs).
2. **8-Thread Scaling Deep Design & `/tmp` Verification Probes:**
   - Prototype `universal-fork-join-pool-nim` v1.3.0 (64 B cache-line padding + three-phase spin–yield–park backoff + `bmCond`-aware `SenseBarrier`) and measure both uncontended AND 1-background-hog contended scaling at `T = 1, 2, 4, 6, 8` on `soft_snh_cube_n12` and `settled_1000_box_pile`.
   - Prototype single-`parallelTeam` substep dispatch for `xpbd.nim` and check if `world.nim` `substepTeamWorker` benefits from skipping barriers on empty/tiny colors.
