# 3D Aerodynamics World Coupling, Forward-Flight BEMT & VRS Inflow (Slice 48, Slot 1)

- **Cycle:** 189 (Slot 1 — Deep Research & Live World-Coupling Prototype, Even Creative Physics Track -> Build Slice 48)
- **Date:** 2026-12-25
- **Target Build Slice:** Build Slice 48 (Even Creative Physics Exploration)
- **Prototypes Verified:** `vault/prototypes/cycle189_aero_world_proto.nim` & `vault/prototypes/cycle189_aero_scenarios.nim` (Nim 2.4.4, `-d:release -d:nimAllocStats`, `--mm:arc` & `--mm:orc`, `float64` & `float32`)
- **Planned Cartograph Widget:** NEW `universal-aerodynamics3d-nim` v1.0.0 (live-imported via `src/nim_physics/fields/aerodynamics.nim`, advancing Gate 4 ledger from `42 total / 33 live` to `43 total / 34 live`)

---

## 1. Objectives & Scope

Building on Cycle 188 (Slot 0, Note 189), this wake solves three deep engineering challenges before Slot 2 pre-flight freeze:
1. **General 3D rotor inflow across all flight regimes:** Hover, axial climb, forward edgewise flight (Glauert 1926), Vortex Ring State (VRS) descent, and windmill-brake descent, with guaranteed bounded convergence and zero NaN.
2. **Azimuthal 3D Blade-Element Momentum Theory (BEMT) in forward flight:** Capturing advancing/retreating-blade asymmetry, reversed-flow inner blade regions, in-plane H-force, lateral Y-force, rolling moment ($M_{\text{roll}}$), and pitching moment ($M_{\text{pitch}}$).
3. **End-to-end `PhysicsWorld[T]` coupling & determinism:** Full 6-DoF glider phugoid + roll damping, 4-rotor quadrotor hover + Cheeseman–Bennett ground effect + yaw torque imbalance, spinning Robins–Magnus baseball + Morrison (2013) terminal-velocity sweep, zero steady-state heap allocations under `-d:nimAllocStats` (ARC & ORC), and bit-exact `S == T1 == T4 == T8` hashes across `soCanonical`, `soColoredScalar`, and `soColoredSimd`.

---

## 2. Mathematical Formulation & Literature Basis

### 2.1 Glauert (1926) Forward-Flight Disk Inflow + Smoothed Johnson (2005) VRS Bridge
Normalize axial flow $\bar{v}_z = V_z / v_h$ (positive climbing) and in-plane edgewise flow $\bar{v}_x = V_x / v_h \ge 0$ by the hover induced velocity $v_h = \sqrt{T / (2 \rho A)}$.
- **Momentum theory (climb, hover, forward flight, and windmill brake):** Solve the Glauert residual
  $$r(\bar{v}) = \bar{v}\sqrt{\bar{v}_x^2 + (\bar{v}_z + \bar{v})^2} - 1 = 0$$
  via strictly monotone bounded bisection (`maxBisectIters = 51` in `float64`, `22` in `float32`), matching exact analytical climb $\bar{v} = -\bar{v}_z/2 + \sqrt{\bar{v}_z^2/4 + 1}$ to `4.441e-16` (`f64`) / `2.384e-07` (`f32`) and exact windmill brake to `7.451e-09` (`f64`) / `1.729e-04` (`f32`).
- **Vortex Ring State (VRS) bridge (Johnson 2005, NASA/TP-2005-213477):** Inside the empirical VRS envelope ($\bar{v}_z \in (-2, 0)$ at low $\bar{v}_x$), momentum theory loses uniqueness because wake recirculation violates the slipstream assumption. Johnson's cubic baseline in $\bar{v}_z$ has a finite jump across the lower VRS boundary at nonzero $\bar{v}_x$ (`max |dv/vh| = 0.06610` per $\Delta \bar{v}_z = 0.002$ at $\bar{v}_x = 0.3$). Applying a $C^1$ hermite blend across the lower VRS boundary cuts the max step jump **8.4×** at $\bar{v}_x = 0.3$ (`0.06610 -> 0.00789`) and **14.7×** at $\bar{v}_x = 0.6$ (`0.05924 -> 0.00404`) with `0` NaNs across the entire $(\bar{v}_x, \bar{v}_z)$ sweep.

### 2.2 Azimuthal 3D BEMT Rotor in Forward Flight (Leishman 2006)
Discretize the rotor disk into $N_r = 20$ radial annuli over $[R_{\text{hub}}, R]$ and $N_\psi = 72$ azimuth stations $\psi \in [0, 2\pi)$:
- Tangential airspeed $U_T(r, \psi) = \Omega r + V_x \sin\psi$ (retreating-blade reversed flow $U_T < 0$ is handled cleanly by the $360^\circ$ Viterna–Corrigan polar: `10` reversed samples at $\mu = 0.20$, `50` at $\mu = 0.30$).
- Perpendicular airspeed $U_P(r, \psi) = V_z + v_i$, inflow angle $\phi = \operatorname{atan2}(U_P, U_T)$, Prandtl tip-loss factor $F(r, \phi)$.
- Fixed-point relaxation $v_i^{(k+1)} = v_i^{(k)} + 0.5 (v_{i,\text{new}} - v_i^{(k)})$ couples blade-element thrust $T$ to disk inflow $v_i = v_h \cdot \text{diskInflowRatio}(V_z/v_h, V_x/v_h)$.
- Integrates total thrust $T$, reaction torque $Q$, in-plane drag $H$-force, lateral $Y$-force, rolling moment $M_{\text{roll}}$ (advancing-blade lift excess), and pitching moment $M_{\text{pitch}}$.

### 2.3 Robins–Magnus Spin Lift (Sawicki–Hubbard–Stronge 2003) & Morrison (2013) Sphere Drag
- Spin ratio $S = r \|\boldsymbol{\omega}\| / \|\mathbf{v}_{\text{rel}}\|$ mapped via the bounded Sawicki–Hubbard–Stronge (2003) baseball $C_L(S)$ curve paired with overflow-safe Morrison (2013) $C_D(\text{Re})$ across $\text{Re} \in [397, 1.72 \times 10^6]$.

---

## 3. Live Prototype Verification (`cycle189_aero_scenarios.nim`, ARC & ORC)

Executed with `nim c -r -d:release -d:nimAllocStats --mm:arc` and `--mm:orc`. **ARC and ORC outputs were 100% byte-for-byte identical** across both `float64` and `float32`:

| Benchmark / Invariant | `float64` (ARC == ORC) | `float32` (ARC == ORC) | Notes / Reference |
|---|---|---|---|
| Hover inflow $\bar{v}(0, 0)$ | `1.000000` | `1.000000` | Exact `1.0` |
| Axial climb $\bar{v}_z \in [0, 4]$ max err | `4.441e-16` | `2.384e-07` | Exact analytic branch |
| Axial windmill $\bar{v}_z \in [-6, -2]$ max err | `7.451e-09` | `1.729e-04` | Exact analytic branch |
| Edgewise level $\bar{v}_x \in [0.25, 5]$ vs fixed-pt | `1.510e-14` (`51` iters) | `2.086e-07` (`22` iters) | Zero NaN across all sweeps |
| VRS lower-edge smoothing ($\bar{v}_x = 0.3 / 0.6$) | `0.00789 / 0.00404` | `0.00790 / 0.00404` | Down from raw `0.06610 / 0.05924` |
| BEMT hover ($R=0.5, N_b=2, 200\,\text{rad/s}$) | `T=54.4447 N, Q=1.91594 Nm, vi=5.3192` | `T=54.4446 N, Q=1.91594 Nm, vi=5.3192` | `H=4.9e-17, Mroll=-3.0e-16` |
| BEMT forward $\mu=0.20$ ($N_\psi=36/72/144$) | `Mroll=9.817677 / 9.817690 / 9.817691` | `Mroll=9.817685 / 9.817683 / 9.817690` | `H=1.0128 N`, `10` reversed samples |
| BEMT axial descent $V_z/v_h \in [0, -3]$ | `T: 54.44 -> 134.30 N` (`7..41` iters) | `T: 54.44 -> 134.30 N` (**`200` iters at -2.5**) | **Trap #1 caught** (see §5) |
| 6-DoF glider phugoid (`PhysicsWorld`, 4 substeps) | `T=8.1014 s, 5 crossings, finite=true` | `T=8.1010 s, 5 crossings, finite=true` | `alphaMean=13.928 deg` (**Trap #2**) |
| 6-DoF glider roll-damping $\tau_{\text{num}}$ vs $\tau_{\text{lin}}$ | `0.11626 s` vs `0.11836 s` (`relErr=1.775e-2`) | `0.11626 s` vs `0.11836 s` (`relErr=1.775e-2`) | `strip Clp=-0.81875` |
| 4-rotor quadrotor 5s hover (`T=0,1,4,8`) | `y=20.00000, vy=0.000000, hash=643B74757C899750` | `y=20.00000, vy=-3e-6, hash=451E95808A8BABA3` | Bit-exact `S==T1==T4==T8` |
| Quadrotor IGE ($z=0.3\,\text{m}$ vs OGE) | `y(2s)=0.71522 m` vs `0.30000 m` | `y(2s)=0.71523 m` vs `0.30000 m` | Cheeseman–Bennett lift-off |
| Quadrotor yaw imbalance (CW $\times 1.05$) | `yawRate(2s)=-1.85021 rad/s` | `yawRate(2s)=-1.85022 rad/s` | Exact counter-torque sign |
| Glider determinism (`soCanonical/ColoredScalar/Simd`) | `FD5F4E53B496ECB3` across `S,T1,T4,T8` | `C30D489A6BE8B12F` across `S,T1,T4,T8` | 100% bit-exact across all 3 orders |
| Steady-state allocs (300 steps mixed scene) | `(allocCount: 0, deallocCount: 0)` | `(allocCount: 0, deallocCount: 0)` | Both ARC & ORC |
| Magnus ball ($\omega_y = \pm 250\,\text{rad/s}$ vs off) | `z = -0.7246 / 0.0000 / +0.7246 m` | `z = -0.7246 / 0.0000 / +0.7246 m` | Exact antisymmetric lateral break |
| Morrison terminal velocity (4 regimes, $\text{Re}\in[397, 1.72\times 10^6]$) | `relErr = 5.095e-5 .. 2.536e-3` | `relErr = 4.516e-6 .. 2.420e-3` | Baseball, droplet, shotput |

---

## 4. `src/nim_physics/dynamics/world.nim` Substep Hook Audit

Audited live `world.nim` against `emSystem` (`stepEmSubstep`) and `mpmSystems` (`stepMlsMpmSubstep`):
- **7 substep execution sites** (identical pattern to `w.emSystem.isActive()`):
  - `step()` 4 branches: lines `5099–5100`, `5131–5132`, `5166–5167`, `5200–5201`.
  - `stepParallel()` intra-island worker (`substepTeamWorker`): lines `5440–5442`.
  - `stepParallel()` serial fallback branches: lines `5791–5792`, `5841–5842`.
- **Parallel-island fast-path guard:** line `5775` must add `and not w.aeroSystem.isActive()` so active aerodynamic bodies stay on the deterministic substep path (or per-body independent aero forces remain bit-exact with serial `step()`).
- **Conditional `worldStateHash`:** lines `5901–5902` — hash `w.aeroSystem` (Wagner states `wagY1`, `wagY2` and active rotor inflow warm-start `lastVi`) **only when `w.aeroSystem.isActive()`**, guaranteeing zero hash regression on all 48 existing test suites and 163 `bench_allocs` rows.

---

## 5. Live Integration Traps Caught for Cycle 190 (Slot 2 Pre-Flight Freeze)

1. **Trap #1 — `float32` BEMT inflow fixed-point oscillation at $V_z/v_h = -2.5$ (`iters=200` vs `10` in `f64`):**
   - `solveRotor` used a single convergence tolerance `T(1e-6)` for both `f64` and `f32`. Near the VRS lower inflection ($V_z/v_h = -2.5$), `float32` bisection rounding (~1e-7) prevents `abs(delta) <= 1e-6 * viNew` from terminating, burning all 200 iterations.
   - **Fix for Slot 2:** Use precision-aware tolerance `when T is float32: T(1e-4) else: T(1e-6)` (and optional Aitken/Steffensen or bounded warm-start `lastVi`) so `f32` converges in `<= 15` iterations everywhere.
2. **Trap #2 — Glider phugoid trim angle (`alphaMean=13.928 deg` near $15^\circ$ stall):**
   - With `tailInc = -7.0 deg`, the prototype glider trimmed just below stall ($13.93^\circ$), giving a clean `8.101 s` phugoid but outside Lanchester's small-angle attached-flow regime.
   - **Fix for Slot 2:** Freeze a clean attached-flow glider trim ($\alpha \approx 5^\circ$, `tailInc ~ -2.5 deg`) for the analytical Lanchester $T_p = \sqrt{2}\pi V_0/g$ test gate, plus a separate high-$\alpha$ stall/recovery adversarial gate.
3. **Trap #3 — External pre-step vs internal per-substep `stepAeroSubstep(h)`:**
   - The Slot 1 prototype called `applyAero(sys, w, dt)` once per frame before `w.step(dt)`. Inside `PhysicsWorld[T]`, hooking `w.stepAeroSubstep(h)` at the 7 `world.nim` substep sites (right beside `stepEmSubstep`) evaluates strip velocities, Wagner semi-chord travel $\Delta s = 2 V h / c$, and stiff Stokes/roll damping at substep cadence $h = \Delta t / N_{\text{sub}}$, improving stability at high spin/speed while keeping `0` steady-state allocations.

---

## 6. Cartograph Audit Confirmation

Re-searched `.cartograph/library/` (`rg -l -i "aero|wing|rotor|bemt|wind|drag|fluid|airfoil|atmosphere|magnus|turbulence|dryden|gust" .cartograph/library --glob "widget.json"`): only existing fluid/acoustic/collision widgets matched; **zero aerodynamics widgets exist**. Confirmed plan: extract, validate, and check in NEW zero-dependency `universal-aerodynamics3d-nim` v1.0.0 in Build Slice 48 and live-import it from `src/nim_physics/fields/aerodynamics.nim` (Gate 4 `42/33 -> 43/34`).

---

## 7. Next Step (Cycle 190, Slot 2 — Pre-Flight Spec Freeze)

1. Freeze exact public API for `universal-aerodynamics3d-nim` v1.0.0 and thin adapter `src/nim_physics/fields/aerodynamics.nim` (including Trap #1–#3 fixes, warm-started zero-alloc `AeroSystem[T]`, wind-field callbacks with `nimcall` + `ptr` context so zero closure allocs occur, and conditional `worldStateHash`).
2. Run a live pre-flight verification confirming Trap #1 (`f32` VRS `<= 15` iters) and Trap #2 (attached-flow Lanchester phugoid `relErr < 3%`), and freeze the 10-gate `tests/test_slice48_aerodynamics.nim` plan + `examples/flight_dynamics.nim` + `benchmarks/bench_suite.nim` entry.
