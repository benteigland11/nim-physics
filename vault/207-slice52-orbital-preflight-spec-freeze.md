# 3D Orbital Mechanics, N-Body Gravitation & Spacecraft Astrodynamics — Pre-Flight Spec Freeze (Slice 52, Slot 2)

- **Cycle:** 206 (Slot 2 — Pre-Build Spec Freeze, Even Creative Physics Track -> Build Slice 52)
- **Date:** 2026-12-25
- **Target Build Slice:** Build Slice 52 (Even Creative Physics Exploration)
- **Authoritative Predecessors:** Note 205 (Cycle 204, Slot 0 — theory & standalone prototypes), Note 206 (Cycle 205, Slot 1 — `world.nim` coupling audit, 4 live traps caught & fixed, Cartograph registry audit)
- **Cartograph Widget Target:** NEW `universal-orbital-nbody3d-nim` v1.0.0 (live-imported via `src/nim_physics/fields/orbital.nim`, advancing Gate 4 ledger from `44/44 live (100.0%)` to `45/45 live (100.0%)`, **0 shadow copies**)

---

## 1. Slot 2 Live Verification Probes (Closing Remaining Open Questions)

An ephemeral probe (`/tmp/cycle206_slice52_spec_probe.nim`, deleted after verification) was compiled and executed on **Nim 2.4.4** (`-d:release -d:nimAllocStats --threads:on --passC:-ffp-contract=off`) across both `float64` and `float32`, and both `--mm:arc` and `--mm:orc` (**`diff exit = 0`**, 100% bit-identical):

| Probe | `float64` Measured | `float32` Measured | Spec Freeze Decision |
|---|---|---|---|
| **`[1a]` $J_2/J_3/J_4$ $-\nabla U = \mathbf{a}$ FD check** | `relErr = 7.885e-09` ($\varepsilon = 10^{-4}$ km) | `relErr = 2.422e-03` ($\varepsilon = 10^{-1}$ km) | Exact conservative gradient verified across all three zonal harmonics. |
| **`[1b]` 10-Orbit Molniya $J_2$ Secular $\dot{\omega}$** ($a=26560$ km, $e=0.74$) | $i=45^\circ$: `+0.11730` (pred `+0.12354`); $i_{\text{crit}}=63.43^\circ$: **`-0.00047`** (pred `0.00000`); $i=75^\circ$: `-0.05224` (pred `-0.05478`) deg/orb | $i=45^\circ$: `+0.11730`; $i_{\text{crit}}=63.43^\circ$: **`-0.00044`**; $i=75^\circ$: `-0.05223` deg/orb | 10-orbit averaging cuts 1-orbit short-period osculation **84×** (`3.957e-2 -> 4.7e-4 deg/orb`) and confirms exact sign reversal across $i_{\text{crit}}$. |
| **`[1c]` Sun-Synchronous LEO 15-Orbit** ($h=600$ km, $i=97.79^\circ$) | `meas = +0.9895` vs Brouwer `pred = +0.9859 deg/day` | `meas = +0.9894` vs `pred = +0.9859 deg/day` | Matches Earth mean motion target ($+0.9856^\circ/\text{day}$) within $0.4\%$. |
| **`[2]` Clohessy–Wiltshire LVLH 2-Impulse Rendezvous** ($T/4$, $r_0=7000$ km) | `linPosErr = 2.776e-16`, `linVelErr = 0.0`, nonlinear Kepler miss `2.6855e-04 km` (`2.013e-04` rel) | `linPosErr = 1.885e-07`, `linVelErr = 0.0`, nonlinear Kepler miss `2.5477e-03 km` (`1.910e-03` rel) | Singularity guard `abs(detXY) < 1e-12 or abs(sin(n*tof)) < 1e-12` returns `ok = false`. |
| **`[3]` Mutual N-Body Figure-8 in `PhysicsWorld[T].step()`** ($T=6.3259$ s, 3163 steps) | `dP = 3.312e-15`, `dL = 2.780e-15`, `|dE/E0| = 1.612e-06`, `closeErr = 2.490e-03`, allocs `(0, 0)` | `dP = 3.817e-07`, `dL = 7.013e-07`, `|dE/E0| = 2.038e-06`, `closeErr = 2.472e-03`, allocs `(0, 0)` | Mutual N-body gravity inside `PhysicsWorld[T].step()` conserves $\mathbf{P}, \mathbf{L}$ to machine precision with strictly zero steady-state allocations. |
| **`[4]` Partial-Substep Tsiolkovsky Burn** (non-integer `burnT = 126.5823 s`, $4000 \to 1000$ kg) | `m = 1000.000`, `prop = 0.0`, `relErr = 1.989e-14` | `m = 999.949` (caught `m -= dm` drift!), `prop = 0.0`, `relErr = 3.590e-05` | **Trap #5 Caught & Frozen:** Store `dryMass` + `propellantMass` and compute `mNew = dryMass + propRemNew` directly so burnout mass is exact `dryMass` in both `f64` and `f32`. |
| **`[5]` `OrbVec3[T]` $\leftrightarrow$ `Vec3[T]` Layout Bridge** | `sizeof` & `offsetOf(x, y, z)` identical (compile-time `static: doAssert`) | `sizeof` & `offsetOf(x, y, z)` identical (compile-time `static: doAssert`) | Zero-copy, zero-alloc adapter in `fields/orbital.nim` with zero external deps in the widget. |

---

## 2. Cartograph Widget Plan (Zero Shadow Duplication)

- **Registry Audit Confirmed (49 total widgets: 44 universal Nim + 5 modeling; `.cartograph/departments/` has only `woodworking`):**
  - **Existing Widgets Reused Directly (Live in `src/`):**
    1. `universal-fp-state-hash-nim` v1.0.0 — canonical FNV-1a hashing in `hashOrbitalSystem`.
    2. `universal-quat3d-nim` v1.0.0 & `universal-inertia3d-nim` v1.1.0 — live spacecraft pose & principal inertia inside `world.nim`.
    3. `universal-curve-validation-nim` v1.0.0 — convergence-order verification in Slice 52 tests (if needed).
  - **Evaluated & Not Reused:** `universal-symplectic-integrators-nim` v1.1.0 is single-particle Verlet/Yoshida4/RK4; multi-body Jacobi WHFast & coupled N-body Verlet/Yoshida4 over `openArray[OrbVec3[T]]` belong in the new orbital widget.
- **NEW Widget to Create, Validate & Check In (Slot 3):**
  - **ID:** `universal-orbital-nbody3d-nim` v1.0.0 (domain: `universal`)
  - **Workflow:** `cartograph create` -> implement standalone `src/orbital_nbody3d_lib.nim`, `tests/test_orbital_nbody3d.nim`, `examples/example_usage.nim`, `widget.json` -> `cartograph validate` -> `cartograph checkin` -> mirror into `cg/universal_orbital_nbody3d_nim/` (never editing `.cartograph/library/` directly, no production deploy/release/merge).
  - **Live Import Rule (Zero Shadow Copies):** `src/nim_physics/fields/orbital.nim` imports `cg/universal_orbital_nbody3d_nim/src/orbital_nbody3d_lib as orb_lib` and delegates 100% of pure math/astrodynamics/N-body/Barnes–Hut kernels to `orb_lib`, re-exporting public types & procs. Advances Gate 4 ledger from **`44/44 (100.0%)`** to **`45/45 (100.0%)`**.

---

## 3. Frozen Public API — `universal-orbital-nbody3d-nim` v1.0.0

**File:** `cg/universal_orbital_nbody3d_nim/src/orbital_nbody3d_lib.nim` (pure Nim, `import std/math` only, generic `T: SomeFloat` for `float32` & `float64`, zero steady-state allocations).

### 3.1 Core Types
```nim
type
  OrbVec3*[T: SomeFloat] = object
    x*, y*, z*: T

  OrbitalElements*[T: SomeFloat] = object
    a*: T         ## Semimajor axis (Inf for parabolic, < 0 for hyperbolic)
    p*: T         ## Semilatus rectum (always > 0, nonsingular across e = 1)
    e*: T         ## Eccentricity (>= 0)
    inc*: T       ## Inclination [0, pi]
    raan*: T      ## Right ascension of ascending node [0, 2*pi)
    argp*: T      ## Argument of periapsis [0, 2*pi)
    nu*: T        ## True anomaly [0, 2*pi)
    u*: T         ## Argument of latitude (circular inclined fallback)
    varpi*: T     ## Longitude of periapsis (elliptic equatorial fallback)
    trueLon*: T   ## True longitude (circular equatorial fallback)

  KeplerResult*[T: SomeFloat] = object
    r*, v*: OrbVec3[T]
    iters*: int
    converged*: bool

  LambertResult*[T: SomeFloat] = object
    v1*, v2*: OrbVec3[T]
    iters*: int
    valid*: bool

  CWRendezvousResult*[T: SomeFloat] = object
    dv1*, dv2*: OrbVec3[T]
    valid*: bool

  NBodyWorkspace*[T: SomeFloat] = object
    rJac*, vJac*, aCart*, aJac*: seq[OrbVec3[T]]
    eta*: seq[T]

  OctNode*[T: SomeFloat] = object
    center*: OrbVec3[T]
    halfSize*: T
    mass*: T
    com*: OrbVec3[T]
    qxx*, qyy*, qzz*, qxy*, qxz*, qyz*: T  ## Traceless quadrupole tensor
    children*: array[8, int32]
    firstBody*: int32
    bodyCount*: int32
    isLeaf*: bool

  BarnesHutTree*[T: SomeFloat] = object
    nodes*: seq[OctNode[T]]
    nextBody*: seq[int32]
    order*: seq[int32]
    maxLeafBodies*: int32   ## Default: 16
    maxDepth*: int32        ## Default: 28
```

### 3.2 Exported Procedures (All Generic `[T: SomeFloat]`)
- **Vector helpers:** `orbVec3(x, y, z)`, `orbZero()`, `+`, `-`, `*`, `orbDot`, `orbCross`, `orbNormSq`, `orbNorm`.
- **Universal Kepler & Orbital Elements:**
  - `func stumpffC2C3*[T: SomeFloat](z: T): tuple[c2, c3: T]` (7-term Horner for `|z| <= 1e-3`, trig/hyperbolic otherwise).
  - `proc keplerPropagate*[T: SomeFloat](r0, v0: OrbVec3[T]; mu, dt: T): KeplerResult[T]` (elliptic period reduction + monotone-bracketed Laguerre–Conway `n = 5` + Rein–Tamayo incremental `(f - 1, gdot - 1)` update).
  - `func cartesianToElements*[T: SomeFloat](r, v: OrbVec3[T]; mu: T): OrbitalElements[T]`
  - `func elementsToCartesian*[T: SomeFloat](el: OrbitalElements[T]; mu: T): tuple[r, v: OrbVec3[T]]`
- **Lambert Targeting & Proximity Rendezvous:**
  - `proc solveLambertIzzo*[T: SomeFloat](r1, r2: OrbVec3[T]; tof, mu: T; prograde = true; multiRev = 0; leftBranch = true): LambertResult[T]` (exact hyperbolic `+(x^2 - 1)` denominator, deterministic orthogonal normal for $180^\circ$ transfers, Izzo 2015 Eq. 31 branch-clamped Householder for $M \ge 1$).
  - `func propagateClohessyWiltshire*[T: SomeFloat](r0, v0: OrbVec3[T]; n, t: T): tuple[r, v: OrbVec3[T]]`
  - `func solveClohessyWiltshireRendezvous*[T: SomeFloat](r0, v0: OrbVec3[T]; n, tof: T): CWRendezvousResult[T]`
- **Symplectic N-Body Integrators (Zero Steady-State Allocations):**
  - `proc ensureNBodyWorkspace*[T: SomeFloat](ws: var NBodyWorkspace[T]; n: int)`
  - `proc computeDirectGravityAccel*[T: SomeFloat](pos: openArray[OrbVec3[T]]; mass: openArray[T]; gConst, eps: T; acc: var seq[OrbVec3[T]])`
  - `func totalNBodyEnergyAndL*[T: SomeFloat](pos, vel: openArray[OrbVec3[T]]; mass: openArray[T]; gConst, eps: T): tuple[energy: T, angMom: OrbVec3[T], linMom: OrbVec3[T]]`
  - `proc stepVerletNBody*[T: SomeFloat](pos, vel: var seq[OrbVec3[T]]; mass: openArray[T]; gConst, eps, dt: T; ws: var NBodyWorkspace[T])`
  - `proc stepYoshida4NBody*[T: SomeFloat](pos, vel: var seq[OrbVec3[T]]; mass: openArray[T]; gConst, eps, dt: T; ws: var NBodyWorkspace[T])`
  - `proc stepWisdomHolman*[T: SomeFloat](pos, vel: var seq[OrbVec3[T]]; mass: openArray[T]; gConst, dt: T; ws: var NBodyWorkspace[T])` (Jacobi coordinates + kick–drift–kick via `keplerPropagate`; recommended in `float64` for multi-decade planetary runs).
- **3D Barnes–Hut Octree (Traceless Quadrupole, Zero Steady-State Allocations):**
  - `proc initBarnesHutTree*[T: SomeFloat](maxLeafBodies = 16'i32; maxDepth = 28'i32): BarnesHutTree[T]`
  - `proc buildBarnesHut*[T: SomeFloat](tree: var BarnesHutTree[T]; pos: openArray[OrbVec3[T]]; mass: openArray[T])` (flat pool `setLen(0)` reuse, bucketed leaves, depth-capped coincident-particle guard, bottom-up BFS quadrupole accumulation).
  - `proc evalBarnesHutAccel*[T: SomeFloat](tree: BarnesHutTree[T]; pos: openArray[OrbVec3[T]]; mass: openArray[T]; gConst, theta, eps: T; useQuadrupole: bool; acc: var seq[OrbVec3[T]])` (stack-allocated `array[256, int32]` traversal).
- **Spacecraft Perturbations & Propulsion:**
  - `func zonalPotential*[T: SomeFloat](r: OrbVec3[T]; mu, rEq, j2, j3, j4: T): T`
  - `func zonalGravityAccel*[T: SomeFloat](r: OrbVec3[T]; mu, rEq, j2, j3, j4: T): OrbVec3[T]` (pole-aligned local Z; rotated to/from arbitrary planet pole axis in `orbital.nim`).
  - `func gravityGradientTorqueBody*[T: SomeFloat](rBody, diagInertia: OrbVec3[T]; mu: T): OrbVec3[T]` (body-frame $(3\mu / r^5)\, \mathbf{r}_b \times (\mathbf{I}_{\text{body}} \mathbf{r}_b)$ — skips zero/locked principal axes without NaNs).
  - `func coRotatingAtmoDragAccel*[T: SomeFloat](rRel, vRel, omegaPlanet: OrbVec3[T]; rRef, rho0, scaleHeight, ballisticCdAOverM: T): OrbVec3[T]`
  - `func tsiolkovskySubstep*[T: SomeFloat](dryMass, propRem, mdot, exhaustVel, dt: T): tuple[dvMag, newPropRem, newMass: T]` (derives `newMass = dryMass + newPropRem` directly — Trap #5 fix, exact burnout mass in `f64` & `f32`).

---

## 4. Frozen Engine Adapter & `PhysicsWorld[T]` Integration Spec

### 4.1 New Module: `src/nim_physics/fields/orbital.nim`
- Live-imports `cg/universal_orbital_nbody3d_nim/src/orbital_nbody3d_lib as orb_lib` and re-exports core types/procs.
- Compile-time `static: doAssert` verifying `sizeof(OrbVec3[T]) == sizeof(Vec3[T])` and field offsets for `float32` and `float64`.
- **Types:**
  - `OrbitalCentralBody*[T: SomeFloat]`: `pos: Vec3[T]`, `body: BodyHandle` (optional `InvalidBody` for fixed inertial center or live dynamic/kinematic planet body), `poleAxis: Vec3[T]` (unit north pole), `omegaVec: Vec3[T]` (planet spin vector), `mu, rEq, j2, j3, j4: T`, `atmoRefRadius, atmoRho0, atmoScaleHeight: T`.
  - `OrbitalThruster*[T: SomeFloat]`: `active: bool`, `dirLocal: Vec3[T]`, `dryMass, propellantMass, mdot, exhaustVel: T`, `scaleInertiaWithMass: bool`.
  - `OrbitalSpacecraft*[T: SomeFloat]`: `body: BodyHandle`, `enableGravityGradient: bool`, `dragAreaCd: T`, `thruster: OrbitalThruster[T]`.
  - `OrbitalNBodyMode* = enum onbDirect, onbBarnesHut`.
  - `OrbitalSystem*[T: SomeFloat]`:
    - `centrals*: seq[OrbitalCentralBody[T]]`
    - `spacecraft*: seq[OrbitalSpacecraft[T]]`
    - `nbodyBodies*: seq[BodyHandle]` (optional mutual N-body gravitation among world bodies)
    - `nbodyG*, nbodyEps*, nbodyTheta*: T`
    - `nbodyMode*: OrbitalNBodyMode`, `nbodyUseQuadrupole*: bool`
    - `time*: T`
    - Pre-allocated zero-alloc scratch: `scratchPos, scratchAcc: seq[OrbVec3[T]]`, `scratchMass: seq[T]`, `bhTree: BarnesHutTree[T]`.
- **Adapter API:**
  - `initOrbitalSystem*[T: SomeFloat](): OrbitalSystem[T]`
  - `isActive*[T: SomeFloat](sys: OrbitalSystem[T]): bool` (`centrals.len > 0 or spacecraft.len > 0 or nbodyBodies.len >= 2`)
  - `addCentralBody*`, `addSpacecraft*`, `addNBodyMember*`, `setThruster*`
  - `hashOrbitalSystem*[T: SomeFloat](h: var StateHasher; sys: OrbitalSystem[T])` (canonical FNV-1a via `universal-fp-state-hash-nim`).

### 4.2 Exact `src/nim_physics/dynamics/world.nim` Hook Diff (7 Substep Sites + 1 Guard + 1 Hash)
Mirroring `vehicleSystem` / `aeroSystem` / `emSystem` line-for-line:
1. **Import & Field:** `import ../fields/orbital`; add `orbitalSystem*: OrbitalSystem[T]` to `PhysicsWorld[T]` (right after `vehicleSystem`, `world.nim:203`) and initialize `orbitalSystem: initOrbitalSystem[T]()` in `initWorld` (`world.nim:318`).
2. **`stepOrbitalSubstep*[T: SomeFloat](w: var PhysicsWorld[T]; h: T)`:**
   - Early return if `not w.orbitalSystem.isActive() or h <= T(0)`.
   - **Pass 1 (Central-body gravity + $J_2/J_3/J_4$ + gravity-gradient torque + co-rotating drag + Tsiolkovsky thruster):** For each spacecraft, read live pose `(posCur, rotCur)` via `w.emLivePose(idx)`, wake island if sleeping, evaluate central-body zonal gravity (rotating `rRel` into planet pole frame via `poleAxis`), body-frame `gravityGradientTorqueBody` rotated back to world frame, `coRotatingAtmoDragAccel`, and `tsiolkovskySubstep` (updating **both** `w.arena.states[idx].invMass` and `w.arena.sims[idx].invMass`, plus optional `invInertiaBody *= mOld / mNew` — Trap #3 & Trap #5). Apply directly to `states[idx].linVel` and `states[idx].angVel`.
   - **Pass 2 (Optional mutual N-body gravitation among `nbodyBodies`):** Gather live positions and masses `1 / sims[idx].invMass` into `scratchPos`/`scratchMass` (zero alloc), compute `scratchAcc` via `computeDirectGravityAccel` or `buildBarnesHut`+`evalBarnesHutAccel`, and apply `states[idx].linVel += fromOrb(scratchAcc[i]) * h`.
   - Advance `w.orbitalSystem.time += h`.
3. **4 Serial Substep Sites (`world.nim:5787, 5823, 5862, 5900`):** `if w.orbitalSystem.isActive(): w.stepOrbitalSubstep(h)` directly after `stepVehiclesSubstep(h)`.
4. **1 `substepTeamWorker` Barrier Site (`world.nim:6148..6151`):** `if w[].orbitalSystem.isActive(): if tid == 0: w[].stepOrbitalSubstep(h); bar[].wait(sense)`.
5. **1 Island-Parallel Guard (`world.nim:6483`):** append `and not w.orbitalSystem.isActive()`.
6. **2 Fallback Substep Sites in `stepParallel()` (`world.nim:6504, 6558`):** call `stepOrbitalSubstep(h)`.
7. **1 Conditional `worldStateHash` (`world.nim:6621`):** `if w.orbitalSystem.isActive(): hashOrbitalSystem(h, w.orbitalSystem)`.
8. **Re-export in `src/nim_physics.nim`:** add `orbital` to `import ./nim_physics/fields/[fields, electromagnetics, aerodynamics, orbital]` and `export fields, electromagnetics, aerodynamics, orbital`.

---

## 5. Frozen 8-Gate Verification, Example, Benchmark & Packaging Plan

### 5.1 Test Suite: `tests/test_slice52_orbital_nbody.nim` (`float64` & `float32`, `--mm:arc` & `--mm:orc`)
- **`S52-1` Universal Kepler Adversarial Sweep & Elements Round-Trip:** 13 eccentricities $e \in [0, 5]$ (incl. near-rectilinear $r_p=10^{-3}, e=0.999$, exact parabolic $e=1$, near-parabolic $0.9999/1.0001$, hyperbolic $e=1.5, 5.0$) $\times$ 4 $\Delta t$ + 10,000-orbit period reduction: `0 NaN`, energy/ang-mom drift `< 1e-11` (`f64`) / `< 5e-4` (`f32`); 6-regime Elements $\leftrightarrow$ Cartesian round-trip `< 1e-13` (`f64`) / `< 1e-5` (`f32`).
- **`S52-2` Izzo (2015) Lambert Adversarial Sweep:** 60 single-rev transfers ($5^\circ$–$355^\circ$ incl. exact $180^\circ$ $\times$ prograde/retrograde $\times$ 3 TOF) + 4 multi-rev ($M=1, 2$ left/right branches): **64/64 valid**, `0 NaN`, round-trip `keplerPropagate` position error `< 1e-10` (`f64`) / `< 5e-4` (`f32`).
- **`S52-3` Symplectic N-Body Integrators:** Sun–Jupiter–Saturn 100 yr (`f64`: Wisdom–Holman beats Verlet by $> 100\times$ with `|dE/E0| < 1e-8`, `dL < 1e-12`, `(0, 0)` allocs; `f32`: bounded Verlet/Yoshida4); Lagrange $L_4$ Trojan 100 orbits ($58^\circ$–$62^\circ$ tadpole libration); 3-body Figure-8 choreography energy/momentum conservation.
- **`S52-4` 3D Barnes–Hut Octree Quadrupole Sweep:** Plummer $N=500$ across $\theta \in \{0.3, 0.5, 0.7\}$ confirming quadrupole beats monopole by $> 2.5\times$ at $\theta=0.5$ (`< 5e-4` RMS); coincident-particle guard (`0 NaN`, exact agreement with direct softened gravity); `(0, 0)` steady-state allocations.
- **`S52-5` Zonal Harmonics ($J_2/J_3/J_4$):** $-\nabla U = \mathbf{a}$ FD agreement; 15-orbit Sun-synchronous LEO $\dot{\Omega} \approx +0.986^\circ/\text{day}$ ($\pm 1\%$); 10-orbit Molniya critical-inclination $i_{\text{crit}} = 63.43^\circ$ secular $|\dot{\omega}| < 0.005^\circ/\text{orb}$ with opposite signs at $45^\circ$ and $75^\circ$.
- **`S52-6` Clohessy–Wiltshire LVLH 2-Impulse Rendezvous:** Quarter-orbit rendezvous linear residual `< 1e-12` (`f64`) / `< 1e-5` (`f32`), nonlinear Kepler miss `< 1e-3` relative (`f64`) / `< 5e-3` (`f32`), singularity guard at $n\,\text{tof} = \pi$.
- **`S52-7` End-to-End `PhysicsWorld[T].step()` Spacecraft & Mutual N-Body Coupling:**
  1. 6-DoF rigid satellite gravity-gradient pitch libration frequency matches analytical $\omega_p = n\sqrt{3(I_2 - I_1)/I_3}$ within `2%`.
  2. Variable-mass Tsiolkovsky finite burn (non-integer `burnT/h`) matches $v_e \ln(m_0/m_{\text{dry}})$ within `1e-12` (`f64`) / `1e-4` (`f32`), with exact `w.bodyMass(h) == dryMass` and synchronized `states`/`sims` `invMass`.
  3. Co-rotating exponential atmospheric drag monotonically decays semimajor axis ($\Delta a < 0$).
  4. Mutual N-body Figure-8 inside `PhysicsWorld[T].step()` (both `onbDirect` and `onbBarnesHut`) conserves $\mathbf{P}, \mathbf{L}$ to `< 1e-13` (`f64`) / `< 1e-5` (`f32`).
- **`S52-8` Determinism, Zero-Alloc & Packaging Gate:** Bit-exact `S == T1 == T4 == T8` hashes across serial & 1/4/8-thread `stepParallel` (active orbital world) + `0.00` steady-state allocs/step + `nimble test` (53/53 suites) + `nimble examples` + `nimble bench_allocs` + `nimble verify_pkg` (3/3 install modes: local, git-url, develop).

### 5.2 Example & Benchmark Additions
- **`examples/orbital_demo.nim`:** Runnable demo showcasing Earth $J_2$ LEO satellite with gravity-gradient attitude libration, Izzo Lambert Hohmann/plane-change transfer burn, and 3-body Figure-8 choreography inside `PhysicsWorld[float64]` (registered in `nimble examples`).
- **`benchmarks/bench_suite.nim` (`orbital_world`):** Oblate central planet ($J_2/J_3/J_4$ + co-rotating exponential atmosphere) + 8 rigid 6-DoF spacecraft (gravity-gradient torque + drag + active Tsiolkovsky burn) + 16 mutual N-body bodies (`onbBarnesHut`, $\theta = 0.5$, quadrupole), verifying deterministic hash and `0.00` allocs/step in both `float64` and `float32`.
