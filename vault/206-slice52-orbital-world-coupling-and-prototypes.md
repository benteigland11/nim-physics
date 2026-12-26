# 3D Orbital Mechanics, N-Body Gravitation & Spacecraft Astrodynamics — World Coupling, Adversarial Hardening & Live Prototypes (Slice 52, Slot 1)

- **Cycle:** 205 (Slot 1 — Research, Synthesis, Live Prototyping & Vault Building, Even Creative Physics Track -> Build Slice 52)
- **Date:** 2026-12-25
- **Target Build Slice:** Build Slice 52 (Even Creative Physics Exploration)
- **Prototype:** `vault/prototypes/cycle205_slice52_orbital_proto.nim` (compiled & executed on Nim 2.4.4, `-d:release -d:nimAllocStats --threads:on`, `float64` & `float32`, `--mm:arc` & `--mm:orc` bit-identical)
- **Planned Cartograph Widget:** NEW `universal-orbital-nbody3d-nim` v1.0.0 (live-imported via `src/nim_physics/fields/orbital.nim`, advancing Gate 4 ledger from `44/44 live (100.0%)` to `45/45 live (100.0%)`)

---

## 1. `PhysicsWorld[T].step()` Coupling Architecture & Zero-Alloc Workspace

Auditing `src/nim_physics/dynamics/world.nim` and `src/nim_physics/dynamics/arena.nim` established the exact integration contract for `OrbitalSystem[T]` (mirroring `emSystem`, `aeroSystem`, and `vehicleSystem`):

1. **Exact Substep Hook Sites (7 substep sites + 1 island-parallel guard + 1 conditional `worldStateHash`):**
   - **4 serial substep sites** in `step()` (`world.nim:5787, 5823, 5862, 5900`): call `if w.orbitalSystem.isActive(): w.stepOrbitalSubstep(h)` directly after `stepVehiclesSubstep(h)`.
   - **1 `substepTeamWorker` barrier site** (`world.nim:6148..6151`): `if w[].orbitalSystem.isActive(): if tid == 0: w[].stepOrbitalSubstep(h); bar[].wait(sense)`.
   - **1 island-parallel guard** (`world.nim:6483`): append `and not w.orbitalSystem.isActive()` so orbital cross-body gravity / central-body coupling never races across islands.
   - **2 fallback substep sites** in `stepParallel()` (`world.nim:6504, 6558`).
   - **1 conditional `worldStateHash`** (`world.nim:6621`): `if w.orbitalSystem.isActive(): hashOrbitalSystem(h, w.orbitalSystem)` using existing `universal-fp-state-hash-nim`, guaranteeing zero hash overhead when inactive and exact `S == T1 == T4 == T8` determinism when active.
2. **Direct Substep Velocity Impulses & Live Pose:**
   - Read live substep pose `(posCur, rotCur)` via `w.emLivePose(idx)` (`sims[idx].pos + states[idx].deltaPos`, `quatFromRotationVector(deltaRotVec) * sims[idx].rot`).
   - Apply gravity, drag, thrust, and gravity-gradient torque directly as velocity impulses `linVel += dVel`, `angVel += (invIW * tauTot) * h` (never via `sims[idx].force`/`torque`, avoiding substep double-scaling).
   - Wake sleeping dynamic spacecraft via `w.wakeIslandOf(idx)` when orbital forces/burns are active.
3. **Body-Frame Gravity-Gradient Evaluation:**
   - Instead of forming full $3	imes 3$ world inertia $\mathbf{I}_{\text{world}} = \mathbf{R}\,\mathbf{I}_{\text{body}}\,\mathbf{R}^T$, rotate $\mathbf{r}$ into body frame $\mathbf{r}_b = \mathbf{q}^{-1}\mathbf{r}$, scale by diagonal principal inertia $I_k = (\text{invInertiaBody}_k > 0 ? 1/\text{invInertiaBody}_k : 0)$, rotate back, and form $\boldsymbol{\tau}_{gg} = (3\mu / r^5)\,\mathbf{r} \times (\mathbf{R}\,\mathbf{I}_{\text{body}}\,\mathbf{r}_b)$. Safely skips locked/infinite-inertia axes with zero NaNs and zero heap allocations.
4. **Dual `invMass` Synchronization for Variable-Mass Thrusters (Trap #3):**
   - In `world.nim`, `arena.states[idx].invMass` drives solver/impulse loops while `arena.sims[idx].invMass` drives `bodyMass(h)`, articulations, Cosserat rods, and fracture. Variable-mass Tsiolkovsky finite burns **must** update BOTH `w.arena.states[idx].invMass` and `w.arena.sims[idx].invMass` (plus optional `invInertiaBody *= mOld / mNew` when `scaleInertiaWithMass` is enabled).
5. **Zero-Alloc Workspace Layout:**
   - `NBodyWorkspace[T]` pre-allocates `rJac, vJac, aCart, aJac: seq[Vec3[T]]` and `eta: seq[T]`.
   - `BarnesHutTree[T]` uses flat pool `nodes: seq[OctNode[T]]` (`setLen(0)` reuse), flat leaf body-list `nextBody: seq[int32]`, BFS topological order `order: seq[int32]`, and stack-allocated `array[256, int32]` traversal stack — **strictly `(0, 0)` steady-state heap allocations**.

---

## 2. Algorithmic Hardening & Real Traps Caught in Slot 1

Live prototyping in `vault/prototypes/cycle205_slice52_orbital_proto.nim` caught and resolved four real numerical/integration traps:

| # | Trap Caught Live | Root Cause | Verified Fix & Impact |
|---|---|---|---|
| **1** | **Kepler Laguerre–Conway non-convergence on near-rectilinear ($r_p=10^{-3}, e=0.999$) & near-parabolic ($e \in [0.9999, 1.0001]$)** | Naive initial guess $\chi_0 = \sqrt{\mu}\,\Delta t\,\alpha$ is tiny near $\alpha \to 0$ and Laguerre can overshoot across steep periapsis curvature (`maxDE=7.736e-02`, `maxIters=50`). | Since $F'(\chi) = r(\chi) > 0$ everywhere, $F(\chi)$ is strictly monotonically increasing; tracking a monotone bracket `[chiLo, chiHi]` with bisection fallback cut `maxDE` to **`3.653e-14` (`f64`) / `6.104e-05` (`f32`)**, `maxIters` to **13 / 18**, **0 NaN**. |
| **2** | **Izzo (2015) Lambert hyperbolic sign inversion & multi-rev branch jumping** | (a) Hyperbolic $T(x)$ ($x > 1$) divided by `-(x^2 - 1)` instead of `+(x^2 - 1)`, flipping sign and failing 28/60 single-rev transfers (`maxPosRel=5.324e+19`). (b) Ad-hoc multi-rev guesses near $x_{\min}$ jumped across branches (only 2/4 ok). | Fixed hyperbolic $T(x) = (x - \lambda y - \psi/\sqrt{x^2-1})/(x^2-1)$, added deterministic orthogonal transfer normal for exact $180^\circ$ transfers, and implemented Izzo (2015) Eq. (31) branch-clamped Householder on `(-1, xMin)` / `(xMin, 1)`: **60/60 single-rev valid** (`1.256e-12` `f64` / `1.656e-04` `f32`, 4–5 iters, 0 NaN) and **4/4 multi-rev ($M=1,2$ L/R) valid** (`4.552e-13` `f64` / `6.564e-06` `f32`). |
| **3** | **`BodyState.invMass` vs `BodySim.invMass` split on variable-mass burns** | Updating only `states[idx].invMass` leaves `w.bodyMass(h)` and joint/rod/fracture consumers reading stale initial mass. | Sync both `states[idx].invMass` and `sims[idx].invMass` (plus `invInertiaBody` scaling) on every burn substep: `bodyMass=1000.000`, Tsiolkovsky `relErr=7.275e-14` (`f64`) / `3.367e-07` (`f32`). |
| **4** | **Barnes–Hut single-body leaf overhead & coincident-particle infinite subdivision** | `MaxLeafBodies=1` creates ~4000 nodes at $N=2000$ (`18.52 ms`, `RMS=1.054e-3` at $N=500, \theta=0.5$) and infinite-loops on identical particle coordinates. | Bucketed leaves (`MaxLeafBodies=16`) + depth cap (`MaxTreeDepth=28`) with flat `nextBody` linked-list leaf storage: cuts $N=500, \theta=0.5$ Quad RMS **2.65×** (`1.054e-3 -> 3.976e-4`), cuts $N=2000$ runtime `18.52 -> 13.24 ms`, `err=0.000e+00` & 0 NaN on coincident particles, strictly `(0, 0)` allocs. |

**Honest `float32` Symplectic Guidance:** On near-circular outer giant orbits (Sun–Jupiter–Saturn, 100 yr, $h=0.05$ yr), `float64` Wisdom–Holman (`4.087e-09`) beats Verlet (`9.433e-07`) by **230.8×** and matches Yoshida4 (`1.033e-09`) at 1/4 the force evaluations; in `float32`, however, Jacobi round-trips + trig Stumpff evaluations introduce `2.313e-04` rounding noise vs Cartesian Verlet `5.625e-06` / Yoshida4 `2.206e-06`. Recommend `float64` for long-term Wisdom–Holman planetary integrations, while `float32` remains clean for games, Kepler propagation, Lambert targeting, Barnes–Hut, and `PhysicsWorld[float32]` spacecraft dynamics.

---

## 3. Live Prototype Verification (`vault/prototypes/cycle205_slice52_orbital_proto.nim`)

Compiled & executed on Nim 2.4.4 (`-d:release -d:nimAllocStats --threads:on`); **`--mm:arc` and `--mm:orc` are 100% bit-identical (`diff exit = 0`) across every non-timing line in both `float64` and `float32`**:

| Test | `float64` Measured | `float32` Measured | Verification Notes |
|---|---|---|---|
| **[A] Universal Kepler Sweep** (13 eccs $\times$ 4 dt, incl. $e \in [0, 5]$, $r_p=10^{-3}$, 10,000-orb) | `maxDE=3.653e-14`, `maxDH=1.057e-12`, `maxW=1.056e-12`, `maxIters=13`, `NaNs=0`, `10k-orb=1.782e-10` | `maxDE=6.104e-05`, `maxDH=2.094e-04`, `maxW=2.093e-04`, `maxIters=18`, `NaNs=0`, `10k-orb=5.740e-02` | Monotone-bracketed Laguerre–Conway ($n=5$) + period reduction |
| **[B] Elements $\leftrightarrow$ Cartesian** (6 regimes incl. eq/circ/hyp/retro) | `maxPosRel=8.263e-16`, `maxVelRel=7.644e-16` | `maxPosRel=2.524e-07`, `maxVelRel=2.097e-07` | Singularity-safe $p$, $u$, $\varpi$, $l$ handling |
| **[C] Izzo Lambert Single-Rev** (60 cases: $5^\circ$–$355^\circ$ incl. $180^\circ$ $\times$ pro/retro $\times$ 3 TOF) | **60/60 valid**, `maxPosRel=1.256e-12`, `maxIters=4`, `NaNs=0` | **60/60 valid**, `maxPosRel=1.656e-04`, `maxIters=5`, `NaNs=0` | Round-trip verified via `keplerPropagate` |
| **[C] Izzo Lambert Multi-Rev** ($M=1, 2$, left & right branches) | **4/4 ok**, `maxPosRel=4.552e-13` | **4/4 ok**, `maxPosRel=6.564e-06` | Halley $T_{\min}(M)$ + Eq. (31) branch-clamped Householder |
| **[D1] Sun–Jup–Sat 100 yr** ($h=0.05$ yr) | WH `4.087e-09` (`dL=8.725e-14`), Verlet `9.433e-07`, Yoshida4 `1.033e-09`, allocs `(0, 0)` | WH `2.313e-04`, Verlet `5.625e-06`, Yoshida4 `2.206e-06`, allocs `(0, 0)` | **230.8×** WH gain over Verlet in `f64`; zero allocs |
| **[D2] Lagrange $L_4$ Trojan** (100 Jup orbits, $+2^\circ$ pert) | `sepDeg in [58.02, 62.04]`, `|dE/E0|=1.363e-12` | `sepDeg in [58.06, 62.03]`, `|dE/E0|=1.062e-03` | Stable tadpole libration around $60^\circ$ |
| **[E] Barnes–Hut $N=500$ $\theta$ sweep** (bucketed leaf=16) | $\theta=0.3$: Mono `1.257e-04` / Quad `2.635e-05` (**4.8×**); $\theta=0.5$: Mono `1.237e-03` / Quad `3.976e-04` (**3.1×**); $\theta=0.7$: `4.668e-03` / `1.975e-03` | Identical RMS to 4 sig figs (`2.635e-05` @ $\theta=0.3$, `3.976e-04` @ $\theta=0.5$) | Coincident guard: `err=0.000e+00`, `NaN=false` |
| **[E] Barnes–Hut $N=250..2000$ scaling** ($\theta=0.5$ Quad) | $N=250$: `0.27ms` / `0.14ms` (`0.50x`); $N=1000$: `3.73ms` / `2.20ms` (`0.59x`); $N=2000$: `13.24ms` / `8.75ms` (`0.66x`); allocs `(0, 0)` | $N=250$: `0.29ms`; $N=1000$: `3.71ms`; $N=2000$: `13.80ms` (`0.69x`); allocs `(0, 0)` | Monotonic $O(N\log N)$ crossover trend; `(0, 0)` steady-state allocs |
| **[F] Molniya $J_2$** (1 orb, $e=0.74$) | $i_{\text{crit}}=63.43^\circ$: `dArgp=3.9567e-02 deg/orb` (short-period $O(J_2)$); $i=45^\circ$: `0.1170` vs `0.1235 deg/orb` | $i_{\text{crit}}$: `3.9615e-02 deg/orb`; $i=45^\circ$: `0.1168` vs `0.1235 deg/orb` | Slot 2 test will average 10 orbits to isolate secular $\dot{\omega} \approx 0$ |
| **[G1] `PhysicsWorld` GG Libration** (30k steps, 1500 s) | `omegaMeas=1.491517e-02` vs `1.473911e-02` (`relErr=1.194e-02`), 4 crossings, allocs `(0, 0)` | `omegaMeas=1.491327e-02` (`relErr=1.182e-02`), 4 crossings, allocs `(0, 0)` | Coupled 6-DoF rigid satellite inside `PhysicsWorld[T].step()` |
| **[G2] `PhysicsWorld` Tsiolkovsky Burn** ($4000 \to 1000$ kg) | `v=4350.369151 m/s` (`relErr=7.275e-14`), `bodyMass=1000.000`, `propRem=0.0` | `v=4350.370605 m/s` (`relErr=3.367e-07`), `bodyMass=1000.000` | Exact dual `states`/`sims` `invMass` sync |
| **[G3] `PhysicsWorld` Co-Rotating Atmo Drag** | `a: 100.0000 -> 99.7190` (`dA=-0.2810 < 0`) | `a: 100.0000 -> 99.7192` (`dA=-0.2808 < 0`) | Exponential atmosphere + planet rotation $\boldsymbol{\omega}_p \times \mathbf{r}$ |
| **[G4] Determinism `S == T1 == T4 == T8`** (8 craft, $J_2/J_3/J_4$+GG+drag) | `0xaadce54891a0abbe` (`eq=true`) | `0x43e96cd9c3ad2451` (`eq=true`) | Bit-exact across serial & 1/4/8-thread `stepParallel` |

---

## 4. Cartograph Registry Search, Reuse & Extraction Plan

Verified `.cartograph/departments/` (only `woodworking`) and all **44 universal Nim widgets** + 4 modeling widgets in `.cartograph/library/`:
- **Reused Directly (Already Live in `nim-physics`):**
  - `universal-fp-state-hash-nim` v1.0.0 — canonical FNV-1a hashing in `hashOrbitalSystem`.
  - `universal-quat3d-nim` v1.0.0 & `universal-inertia3d-nim` v1.1.0 — live pose and world inertia in `world.nim`.
  - `universal-curve-validation-nim` v1.0.0 — convergence-order ($p, R^2$) validation in Slice 52 tests.
- **Evaluated & Not Reused for N-Body:** `universal-symplectic-integrators-nim` v1.1.0 is single-particle Verlet/Yoshida4/RK4; multi-body Jacobi WHFast & coupled N-body Verlet/Yoshida4 over `openArray[Vec3[T]]` belong in the new orbital widget.
- **NEW Widget to Author & Check In (Slice 52):** **`universal-orbital-nbody3d-nim` v1.0.0** (generic `T: SomeFloat`, zero external deps, zero steady-state allocations, standalone `src/`, `tests/`, `examples/`), live-imported by `src/nim_physics/fields/orbital.nim` via `from cg/universal_orbital_nbody3d_nim/src/orbital_nbody3d_lib as cgOrbital import nil`, advancing Gate 4 from **44/44 (100.0%)** to **45/45 (100.0%) live**.

---

## 5. Slot 2 Pre-Flight Spec Freeze Checklist (Cycle 206)

1. **Freeze `universal-orbital-nbody3d-nim` v1.0.0 Public API & Types:**
   - Pure-math kernels: `OrbVec3[T]` (or layout-compatible `Vec3[T]` bridge), `stumpffC2C3`, `keplerPropagate` (monotone-bracketed Laguerre–Conway + Rein–Tamayo incremental `(f-1, gdot-1)`), `OrbitalElements[T]` + `cartesianToElements` / `elementsToCartesian`, `solveLambertIzzo` (single-rev $M=0$ + multi-rev $M\ge 1$ left/right + $180^\circ$ guard), `solveClohessyWiltshireRendezvous` / `propagateClohessyWiltshire`, `NBodyWorkspace[T]` + `stepWisdomHolman` / `stepVerletNBody` / `stepYoshida4NBody`, `BarnesHutTree[T]` (bucketed `MaxLeafBodies=16`, `MaxTreeDepth=28`, traceless quadrupole), `zonalGravityAccel` ($J_2/J_3/J_4$), `gravityGradientTorque`, `tsiolkovskyBurnStep`, `coRotatingAtmoDragAccel`.
2. **Freeze `src/nim_physics/fields/orbital.nim` & `world.nim` Coupling:**
   - `OrbitalCentralBody[T]`, `OrbitalSpacecraft[T]`, `OrbitalNBodyMember[T]` (optional mutual N-body gravity among registered world bodies via direct or Barnes–Hut), `OrbitalSystem[T]`, `stepOrbitalSubstep`, `hashOrbitalSystem`.
   - Exact diff plan for all 7 `world.nim` substep sites + island-parallel guard + conditional `worldStateHash` + re-export from `src/nim_physics.nim`.
3. **Freeze 8-Gate Test Plan (`tests/test_slice52_orbital_nbody.nim`, `f64` & `f32`, ARC & ORC):**
   - `S52-1`: Universal Kepler adversarial sweep ($e \in [0, 5]$, $r_p=10^{-3}$, 10,000-orbit period reduction) + Elements $\leftrightarrow$ Cartesian 6-regime round-trip.
   - `S52-2`: Izzo (2015) Lambert 60-case single-rev sweep (incl. $180^\circ$, hyperbolic, retrograde) + Multi-rev $M=1,2$ L/R branches.
   - `S52-3`: Wisdom–Holman Jacobi vs Verlet vs Yoshida4 (Sun–Jup–Sat 100 yr, $e=0.9$ comet, Lagrange $L_4$ Trojan 100 orbits, 3-body Figure-8).
   - `S52-4`: 3D Barnes–Hut octree traceless quadrupole accuracy ($\theta \in \{0.3, 0.5, 0.7\}$), coincident-particle guard, zero-alloc steady-state.
   - `S52-5`: $J_2/J_3/J_4$ zonal harmonics gradient FD, Sun-sync LEO regression, and 10-orbit Molniya critical-inclination secular check.
   - `S52-6`: Clohessy–Wiltshire LVLH 2-impulse rendezvous validated against nonlinear Kepler propagation.
   - `S52-7`: End-to-end `PhysicsWorld[T].step()` rigid-body spacecraft coupling (gravity-gradient libration, dual-`invMass` Tsiolkovsky finite burn, co-rotating atmospheric drag).
   - `S52-8`: Bit-exact determinism `S == T1 == T4 == T8` + `0.00` steady-state allocs/step + `nimble verify_pkg` 3/3 modes.
4. **Freeze Demo & Benchmark Specs:** `examples/orbital_demo.nim` and `benchmarks/bench_suite.nim` `orbital_world` entry.
