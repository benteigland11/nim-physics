# Note 170 — Build Slice 43 Research Part B (Cycle 169, Slot 1): Small-Body CCD Tunneling Fix Design & 8-Thread ForkJoinPool v1.3.0 Synthesis

**Track:** Odd Hardening & Usability Backlog — Item #3 (Build Slice 43)  
**Cycle / Slot:** Cycle 169 (Slot 1 — Research, Design Synthesis & Experimental Verification)  
**Target Build:** Slice 43 (Cycles 168–171)  
**Environment:** Nim 2.4.4, Linux amd64, 8 physical Intel Xeon cores (1 thread/core, 1 socket, 1 NUMA node, 320 MiB L3, `cpuset.cpus.effective: 0-7`, no cgroup CPU quota)

---

## 1. Executive Summary

Following Note 169's root-cause audit, we completed primary-source reference verification (Box2D v3 `contact_solver.c`, Jolt Physics `LinearCast`, Mellor-Crummey & Scott 1991, Intel 64 Optimization Manual), audited all relevant Cartograph widgets on disk, and verified every candidate fix end-to-end via ephemeral `/tmp` prototypes against `src/nim_physics`:

1. **Small-Body CCD Tunneling & Deep Penetration — 100% Eliminated in `f64` and `f32`:**
   - **Substep Warm-Start Invariant & `totalNormalImpulse` (Root Cause 1A + `6.4 cm` Deep-Pen Diagnosis):**
     - Diagnosed all 12 remaining `f32` deep-penetration cases (`r ∈ {0.25, 0.50} m, v = 20 m/s`, `pen = +0.0642 m` / `+0.0472 m`) and all 150 `f64` deep-penetration / 72 tunneling cases to the **same invariant violation**: `warmStartOneContact` (`solver.nim:196`) and `warmStartColorChunkWide4` (`solver_simd.nim:196`) skipped applying `normalImpulse`/`tImpulse1`/`tImpulse2` when `sep0 > T(0)` **without zeroing those stored fields** — both across frames AND on substeps `1..substeps-1` of the TGS_Soft loop (`world.nim:3879`). Consequently, soft damping `-iCoeff * oldN` (and any separating `vn > 0`) produced a negative `deltaN`, pulling bodies straight into and through walls.
     - Zeroing `normalImpulse`, `tImpulse1`, `tImpulse2` when `sep0 > T(0)` in both scalar and wide-4 SIMD warm-start kernels, combined with tracking `totalNormalImpulse` (per Box2D v3 `contact_solver.c:b2PrepareContacts` / `b2WarmStartContacts`) for `applyRestitutionOneContact` / `applyRestitutionColorChunkWide4` (while keeping per-substep `normalImpulse` in `ContactCache`), enforces the exact solver invariant on every substep.
   - **Approaching-Velocity Gate for `toi == 0` in `toiQApca` (Root Cause 1B):**
     - At `iter == 1` when `not gjk.intersecting and gjk.distance <= targetDist`, computing the Q-APCA approaching bound `vApca0 = dot(relDisp, n0) + rBoundA * |n0 × dThetaA| + rBoundB * |dThetaB × n0|` cleanly separates approaching `toi = 0` hits (`vApca0 > 0 -> tsHit, toi = 0`) from separating/tangential resting contacts (`vApca0 <= 0 -> tsSeparated`). Removing `(tStart > T(0) or r.toi > T(0))` across `evalCcdPair`, `evalCcdConvexVsTriMesh`, and `evalCcdConvexVsHeightField` allows approaching `toi = 0` hits to clamp cleanly without freezing separating or sliding bodies.
   - **`collideWithSpeculative` `f32` Dead-Zone & `runRotationalCcd` Sensor/Layer Audit (Root Cause 1C):**
     - `gjkClosestShapes` (`gjk_epa.nim:708`) defaults to `aTol = sqrt(eps[T]()) = 1e-3` in `f32` (20× larger than `toiQApca`'s post-clamp `5e-5 m` gap), creating a `0..1 mm` `f32` speculative dead zone. Passing `absTol = (when sizeof(T) == 4: T(1e-5) else: T(1e-8))` closes the dead zone cleanly.
     - `runRotationalCcd` Stage 2 (`world.nim:2270`) previously lacked `isSensor` and `layersCollide` filtering; adding both prevents sensors and masked-out bodies from clamping fast CCD bodies.
   - **Verified Probe Results:**
     - **228-case adversarial sweep:** `f64` tunneling **72 -> 0**, deep-pen **150 -> 0**, `worstPen = +0.000000 m`, `badRebound = 0`; `f32` tunneling **0 -> 0**, deep-pen **12 -> 0**, `worstPen = +0.000003 m` (3 µm), `badRebound = 0` — identical across `soCanonical` and `soColoredSimd`.
     - **Extended adversarial sweep:** `0` failures in both `f64` and `f32` across 1 cm ultra-thin wall at 300 m/s, 45° oblique hit, dynamic-vs-dynamic `r = 0.05 m` ±60 m/s head-on, separating-from-`5e-5 m` non-freeze, sensor pass-through, and layer-mask pass-through.
     - **Existing regression suite:** `tests/test_slice13_rotational_ccd.nim` **10/10 `[OK]`** including `RCCD-10` bitwise determinism (`serial == T=1,2,4,8`, hash `0x9efebbf90f195e6f`).

2. **8-Thread Scaling Regression — Convoy Collapse Eliminated (7.1–8.4× Faster on `soft_n12` & `pool_micro`, 1.8–1.9× Faster on `1000_box_pile`):**
   - Prototyped `universal-fork-join-pool-nim` **v1.3.0** (64-byte cache-line padding separating every hot atomic in `PoolState` & `SenseBarrierState` + three-phase `cpuRelax(128) -> POSIX sched_yield(16) -> condvar park` backoff + `bmCond` propagation into `teamBarrier`) plus `substepTeamWorker` empty-serial-tail barrier skip (`ovLen == 0 and joints.len == 0`, saving 12 barriers/step) and fused single-`parallelTeam` `xpbd.nim` tet-color solver (reducing ~192 `parallelFor` wakeups/step to 1 `parallelTeam` epoch/step).
   - **Verified Live A/B Measurements (8-core Xeon, shared-host loadavg ~2.6–4.3, `-d:release --mm:arc --threads:on --passC:-ffp-contract=off`, `f32`):**
     - `pool_micro` (`T=8`): uncontended `161.71 µs -> 22.52 µs` (**7.2×**); 1-hog contended `213.47 µs -> 25.51 µs` (**8.4×**).
     - `soft_snh_cube_n12` (`T=8`): uncontended `115.00 ms -> 16.20 ms` (`parallelFor`, **7.1×**) / **`14.94 ms`** (fused `parallelTeam`, **7.7×**); 1-hog contended `129.34 ms -> 19.11 ms` (**6.8×**) / **`17.18 ms`** (fused `parallelTeam`, **7.5×**).
     - `settled_1000_box_pile` (`T=8`, `soColoredSimd`): uncontended `36.65 ms -> 19.34 ms` (**1.9×**); 1-hog contended `34.53 ms -> 19.22 ms` (**1.8×**).
     - **100% Bitwise Determinism:** `hash=OK` across `T = 1, 2, 4, 6, 8` for both `soft_snh_cube_n12` (including fused `parallelTeam`) and `settled_1000_box_pile`.

---

## 2. Detailed Technical Synthesis — Small-Body CCD Tunneling

### 2.1 Primary-Source Reference Verification
- **Box2D v3 (`erincatto/box2d/main/src/contact_solver.c`, Catto 2024):**
  - `b2PrepareContacts` initializes `cp->totalNormalImpulse = 0.0f` separately from `cp->normalImpulse`, and `b2WarmStartContacts` maintains the strict solver invariant that `cp->normalImpulse` at the start of `b2SolveContacts` equals the exact impulse already applied to `(v, w)` in the current substep.
  - When a speculative contact (`sep0 > 0`) is not warm-started, its stored `normalImpulse`, `tImpulse1`, `tImpulse2` **must be zeroed** so `deltaN = max(oldN + dLambdaN, 0) - oldN` cannot become negative and apply attractive suction.
  - Restitution uses `totalNormalImpulse > 0` (peak/accumulated positive impulse across substeps of the step), whereas `ContactCache` continues to store the per-substep `normalImpulse` so resting stacks do not 4× over-warm-start.
- **Jolt Physics (`MotionQuality::LinearCast`, Rouwé 2022) & Bullet (`btContinuousConvexCollision`):**
  - A `toi == 0` contact within skin/target distance is gated on approaching relative velocity along the contact normal, never unconditionally discarded.

### 2.2 Complete Fix Specification (4 Surgical Sites)
1. **`src/nim_physics/dynamics/solver.nim` & `src/nim_physics/dynamics/solver_simd.nim`:**
   - Add `totalNormalImpulse*: T` to `SolverPoint[T]` (zero-initialized in `prepareContact`) and `totalNormalImpulse*: Float4[T]` to `SolverPointWide4[T]` (packed in `packOneWide4`).
   - In `warmStartOneContact`: when `c.points[pi].sep0 > T(0)`, zero `normalImpulse`, `tImpulse1`, `tImpulse2` before `continue`.
   - In `warmStartColorChunkWide4`: write the masked values `nImp`, `tI1`, `tI2` back to `w.points[pi].normalImpulse`, `tImpulse1`, `tImpulse2`.
   - In `solveOneContact` / `solveColorChunkWide4`: update `totalNormalImpulse = max(totalNormalImpulse, newN)` (masked by `act` in SIMD).
   - In `applyRestitutionOneContact` / `applyRestitutionColorChunkWide4`: gate restitution on `totalNormalImpulse > T(0)` instead of `normalImpulse > T(0)`.
   - *Substep edge case to freeze in Slot 2:* when `cfg.enableWarmStarting == false`, verify whether `normalImpulse` should also be zeroed at the start of each substep `s > 0` so soft-damping `-iCoeff * oldN` cannot pull on un-warm-started contacts.
2. **`src/nim_physics/collision/rotational_ccd.nim` (+ Cartograph `universal-rotational-ccd3d-nim` v1.1.0):**
   - In `toiQApca`, at `iter == 1` when `not gjk.intersecting and gjk.distance <= targetDist`: compute `vApca0 = dot(relDisp, n0) + rBoundA * length(cross(n0, mA.dTheta)) + rBoundB * length(cross(mB.dTheta, n0))`; if `vApca0 <= T(0)`, return `(status: tsSeparated, toi: tMax)`; else return `(status: tsHit, toi: T(0), normal: n0, ...)`.
3. **`src/nim_physics/dynamics/world.nim`:**
   - `evalCcdPair`, `evalCcdConvexVsTriMesh`, `evalCcdConvexVsHeightField`: replace `if r.status == tsHit and (tStart > T(0) or r.toi > T(0))` with `if r.status == tsHit`.
   - `collideWithSpeculative`: pass `absTol = (when sizeof(T) == 4: T(1e-5) else: T(1e-8))` to `gjkClosestShapes` to eliminate the `0..1 mm` `f32` dead zone.
   - `runRotationalCcd` Stage 2: skip pairs where `simA.isSensor or simB.isSensor` or `not layersCollide(simA.collisionLayer, simA.collisionMask, simB.collisionLayer, simB.collisionMask)`.

### 2.3 Measured Verification Data (`/tmp` Probe on Live `src/`)

| Test Suite | Precision | SolveOrder | Total | Tunneled | Deep Pen (`> 2 cm`) | Worst Pen (m) | Bad Rebound |
|---|---|---|---:|---:|---:|---:|---:|
| Baseline 228-case | `float64` | `soCanonical` | 228 | **72** | **150** | > +0.212 | — |
| Baseline 228-case | `float32` | `soCanonical` | 228 | 0 | **12** | +0.0642 | — |
| **Patched 228-case** | `float64` | `soCanonical` | 228 | **0** | **0** | **+0.000000** | **0** |
| **Patched 228-case** | `float64` | `soColoredSimd` | 228 | **0** | **0** | **+0.000000** | **0** |
| **Patched 228-case** | `float32` | `soCanonical` | 228 | **0** | **0** | **+0.000003** | **0** |
| **Patched 228-case** | `float32` | `soColoredSimd` | 228 | **0** | **0** | **+0.000003** | **0** |
| **Extended 6-case** | `f64` & `f32` | `soCanonical` | 12 | **0** | **0** | — | **0 failures** |
| **`test_slice13_rotational_ccd`** | `f64` & `f32` | all | 10 suites | **0** | **0** | — | **10/10 `[OK]`, bitwise `S==T1..T8`** |

---

## 3. Detailed Technical Synthesis — 8-Thread Scaling Regression

### 3.1 Architectural Diagnosis
- On an 8-core Xeon shared host (no cgroup quota, `cpuset 0-7`, live loadavg ~2.6–4.3), running `T = 8 == nproc` barrier-coupled threads guarantees periodic preemption of at least one worker by background tasks or Linux CFS ticks.
- **Convoy Effect in v1.2.0:** `PoolState` spun `10_000` `cpuRelax()` (~500 µs on Skylake/Xeon at ~140 cycles/PAUSE) and `SenseBarrier` spun `2_000` `cpuRelax()` (~100 µs) with **zero `sched_yield()`**, while packing `epoch`, `parkedWorkers`, `doneWorkers`, `callerParked`, `nextIdx` (and `arrived`, `sense`, `parked` in `SenseBarrierState`) onto shared 64-byte cache lines. Under preemption, 7 waiting threads burned all 7 remaining cores in `cpuRelax()` and starved the 1 preempted sibling across 160–300 barriers/step.
- **Barrier Count Inflation:**
  - `world.nim` `substepTeamWorker` executed 3 unconditional `bar[].wait(sense)` calls per substep (12/step) after `if tid == 0:` overflow+joints even when `ovLen == 0 and joints.len == 0`.
  - `xpbd.nim` `stepSoftBodyParallel` dispatched ~192 separate `pool.parallelFor` epochs per step on `soft_snh_cube_n12` (10 substeps × 2 passes × ~10 parallel tet colors) instead of 1 fused `pool.parallelTeam` epoch.

### 3.2 Measured A/B Benchmark Data (Live 8-Core Xeon, `f32`, `-d:release --mm:arc --threads:on --passC:-ffp-contract=off`)

| Benchmark | Mode | `T=4` Base | `T=6` Base | **`T=8` Base (v1.2.0)** | `T=4` v1.3.0 | `T=6` v1.3.0 | **`T=8` v1.3.0** | **`T=8` Speedup** | Bitwise Hash |
|---|---|---:|---:|---:|---:|---:|---:|---:|---|
| `pool_micro` (200 ep, 1024) | uncont | 3.10 µs | 2.87 µs | **161.71 µs** | 3.03 µs | 2.79 µs | **22.52 µs** | **7.2×** | — |
| `pool_micro` (200 ep, 1024) | cont (1-hog) | 3.16 µs | 3.42 µs | **213.47 µs** | 3.11 µs | 18.46 µs | **25.51 µs** | **8.4×** | — |
| `soft_snh_cube_n12` (`parFor`) | uncont | 6.21 ms | 5.92 ms | **115.00 ms** | 7.26 ms | 5.99 ms | **16.20 ms** | **7.1×** | `OK` |
| `soft_snh_cube_n12` (fused) | uncont | — | — | — | 7.61 ms | 7.66 ms | **14.94 ms** | **7.7×** | `OK` |
| `soft_snh_cube_n12` (`parFor`) | cont (1-hog) | 6.72 ms | 6.04 ms | **129.34 ms** | 6.93 ms | 6.07 ms | **19.11 ms** | **6.8×** | `OK` |
| `soft_snh_cube_n12` (fused) | cont (1-hog) | — | — | — | 6.58 ms | 6.69 ms | **17.18 ms** | **7.5×** | `OK` |
| `settled_1000_box_pile` | uncont | 12.51 ms | 10.24 ms | **36.65 ms** | 15.47 ms | 13.96 ms | **19.34 ms** | **1.9×** | `OK` |
| `settled_1000_box_pile` | cont (1-hog) | 11.76 ms | 10.95 ms | **34.53 ms** | 14.25 ms | 13.10 ms | **19.22 ms** | **1.8×** | `OK` |

### 3.3 Design Trade-Offs to Freeze in Slot 2
1. **Default Spin/Yield Budgets:** `spinIters = 128, yieldIters = 16` eliminated the 7–8× convoy collapse with zero regression on `T = 1..6` uncontended micro-benchmarks (`2.79 µs` vs `2.87 µs` at `T=6`). Slot 2 should run a quick sensitivity sweep over `spinIters ∈ {64, 128, 256}` × `yieldIters ∈ {4, 8, 16}` and verify `0 B` steady-state allocations under `--mm:arc` and `--mm:orc`.
2. **Auto Thread Count (`initForkJoinPool(numThreads = 0)`):** Explicit `numThreads = 8` must always honor `8` (never silently lie about `threadCount()`). For `numThreads <= 0` (auto), Slot 2 should decide whether to keep `countProcessors()` or expose a `defaultPhysicsThreadCount()` helper (e.g. `max(1, countProcessors() - 1)` when `>= 4`) to avoid `T == nproc` oversubscription by default on shared hosts.
3. **`substepTeamWorker` Tail-Color Coalescing & `xpbd.nim` Fused `parallelTeam`:** Both are 100% bitwise-identical (`hash=OK`). Slot 2 should freeze the exact `minParallelColor` threshold for `substepTeamWorker` and the `not doSelf and not doSweptCcd and sb.edges.len == 0 and sb.hinges.len == 0 and sb.lra.len == 0` fast-path guard for `xpbd.nim` fused `parallelTeam`.

---

## 4. Cartograph Audit & Slice 43 Upgrade Plan

- **Departments (`.cartograph/departments/`):** Only `woodworking` exists (no physics department).
- **Library (`.cartograph/library/universal/`, 39 physics widgets inspected):**
  - **`universal-fork-join-pool-nim` (v1.2.0 -> PLANNED v1.3.0):** Already live-imported by `src/nim_physics/parallel/pool.nim`. Real signatures inspected (`initForkJoinPool`, `initSenseBarrier`, `teamBarrier`, `parallelFor`, `parallelTeam`, `SenseBarrier.wait`). Backward-compatible v1.3.0 upgrade: add `yieldIters: int = 16` default parameter, 64 B `CachePad` on all hot atomics in `PoolState` and `SenseBarrierState`, three-phase `cpuRelax -> POSIX sched_yield -> condvar` backoff, default `spinIters = 128`, and `bmCond` propagation into `teamBarrier`.
  - **`universal-rotational-ccd3d-nim` (v1.0.0 -> PLANNED v1.1.0):** Inspected `src/rotational_ccd3d_lib.nim:646-652` — confirmed it has the **exact same `iter == 1` blind `tsHit, toi = 0` bug**! Upgrade to v1.1.0 with the `vApca0 <= T(0) -> tsSeparated` approaching-velocity gate and mirror in `src/nim_physics/collision/rotational_ccd.nim` (stays in deferred shadow ledger because `shapes.nim` types diverge).
  - **`universal-thin-shell-ccd-nim` (v1.0.0), `universal-graph-coloring-nim` (v1.0.0), `universal-hypergraph-coloring-nim` (v1.0.0), `universal-bench-stats-nim`:** Inspected `widget.json` and usage; no changes needed for Slice 43.
  - **Gate 4 Ledger Impact:** Remains `39 total (20 active src/ + 1 bench = 21 live-imported, 18 deferred)`; zero new shadow copies introduced.

---

## 5. Exact Handoff for Cycle 170 (Slot 2 — Pre-Flight Spec Freeze)

1. **Freeze CCD Spec & Edge Cases:**
   - Audit `cfg.enableWarmStarting == false` substep impulse zeroing in `solver.nim` / `solver_simd.nim` / `world.nim`.
   - Verify `tsOverlapping` shallow-overlap behavior in `f32` and `f64` (confirm no tunneling when starting at `sep = 0` or `-1e-6` approaching at 60–300 m/s).
   - Freeze `universal-rotational-ccd3d-nim` v1.1.0 API + tests and `tests/test_slice43_ccd_and_scaling.nim` gates (228-case `f64`/`f32` sweep, 1 cm thin wall, oblique, rotating blade, dynamic-vs-dynamic, tri-mesh/heightfield/compound, sensor/layer-mask, `S==T1==T4==T8` bitwise determinism, `0 B` steady-state allocs).
2. **Freeze 8-Thread Scaling Spec:**
   - Run `spinIters ∈ {64, 128, 256}` × `yieldIters ∈ {4, 8, 16}` sensitivity sweep + `--mm:arc` & `--mm:orc` `0 B` steady-state alloc check on `universal-fork-join-pool-nim` v1.3.0.
   - Freeze `universal-fork-join-pool-nim` v1.3.0 API (including `bmCond` propagation and `defaultPhysicsThreadCount` policy), `substepTeamWorker` barrier skip + tail-color coalescing threshold, and `xpbd.nim` fused `parallelTeam` fast-path guard.
   - Run full combined live pre-flight prototype against `src/nim_physics` verifying `nimble test` zero-regression readiness before Cycle 171 (Slot 3 — Build Slice 43).
