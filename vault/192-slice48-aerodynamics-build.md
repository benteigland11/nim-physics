# Cycle 191 (Slot 3 — Build Slice 48): 3D Aerodynamics, Unsteady Lifting Surfaces, Rotor BEMT & PhysicsWorld Coupling

- **Cycle:** 191 (Slot 3 of 4 — Build Wake)
- **Date:** 2026-12-25 (UTC-6) / 2026-12-25 UTC
- **Track:** Even Creative Physics Exploration — Build Slice 48
- **Predecessors:** Note 189 (Slot 0), Note 190 (Slot 1), Note 191 (Slot 2 Pre-Flight Spec Freeze)
- **Status:** SHIPPED & VERIFIED (committed locally on `main`; not pushed).

---

## 1. What Was Built

Implemented the frozen Slice 48 specification (Note 191) across Cartograph, `src/`, `tests/`, `examples/`, and `benchmarks/`, supporting generic `T: SomeFloat` (`float32` and `float64`) and 3D from day 1:

1. **Cartograph Widget — `universal-aerodynamics3d-nim` v1.0.0 (`cg/universal_aerodynamics3d_nim/`):**
   - Pure-Nim, zero-dependency generic library (`src/aerodynamics3d_lib.nim`, `tests/test_aerodynamics3d.nim`, `examples/example_usage.nim`).
   - Implements:
     - ISA 1976 atmosphere (`evalIsa1976`) and Sutherland dynamic viscosity (`sutherlandViscosity`).
     - $C^0$-continuous $360^\circ$ Viterna–Corrigan (1982) airfoil polar (`evalAirfoil360`), Prandtl finite-wing lift slope (`finiteWingLiftSlope`), Wieselsberger ground effect (`wieselsbergerGroundFactor`), and post-stall-safe `stripDrag` (keeping post-stall polar drag intact while scaling induced drag only in the attached branch).
     - Exact exponential R. T. Jones (1940) two-pole Wagner indicial lift lag (`initWagnerSteady`, `stepWagner`).
     - Glauert (1926) forward-flight disk inflow + $C^1$-smoothed Johnson (2005) VRS descent bridge (`glauertAxialInflowRatio`, `diskInflowRatio`).
     - Prandtl tip-loss (`prandtlTipLoss`), Cheeseman–Bennett ground effect (`cheesemanBennettRatio`), and fixed-count bounded-bisection azimuthal 3D BEMT rotor solver (`solveRotor`) emitting all 6 hub loads (`thrust`, `torque`, `hForce`, `yForce`, `rollMoment`, `pitchMoment`) with spin-sign mapping and $\Omega \to 0$ wind-only fallback.
     - Overflow-safe Morrison (2013) all-Reynolds sphere drag (`morrisonSphereCd`) and Nathan/SHS Robins–Magnus lift (`baseballLiftCl`).
   - Validated with `cartograph validate` (engine v3, Nim 2.4.4) and checked in to `.cartograph/library/universal/universal-aerodynamics3d-nim`.

2. **Thin Adapter — `src/nim_physics/fields/aerodynamics.nim` (re-exported from `src/nim_physics.nim`):**
   - Live-imports `cg/universal_aerodynamics3d_nim/src/aerodynamics3d_lib` with zero shadow duplication.
   - Provides `AeroSystem[T]`, `AeroAttachment[T]` (`akLiftingSurface`, `akRotor`, `akSphere`), zero-closure `AeroWindFn[T]` (`nimcall` + `pointer` ctx), `addLiftingSurface`, `addRotor`, `addSphere`, `setWind`, `stepAeroSubstep`, and `hashAeroSystem`.
   - All `seq` storage (Wagner strip states, attachment list) is pre-allocated at attach time; `stepAeroSubstep` performs zero heap allocations.

3. **`PhysicsWorld[T]` Coupling (`src/nim_physics/dynamics/world.nim`):**
   - Added `aeroSystem*: AeroSystem[T]` initialized in `initWorld`.
   - Wired `if w.aeroSystem.isActive(): w.stepAeroSubstep(h)` at all 7 substep sites immediately after `stepEmSubstep` (including `substepTeamWorker` thread-0 barrier), applying aerodynamic impulses ($\mathbf{F}h$, $\boldsymbol{\tau}h$) directly to linear/angular velocity so impulses never multiply across substeps.
   - Updated island-parallel guard to exclude active aerodynamics (`and not w.aeroSystem.isActive()`) and `worldStateHash` to hash aero state only when active (leaving inactive world hashes bit-exact unchanged).
   - Wakes sleeping dynamic bodies on nonzero aerodynamic impulse and skips destroyed bodies safely.

4. **Tests, Example & Benchmark:**
   - `tests/test_slice48_aerodynamics.nim`: 10-gate verification suite (`S48-1`..`S48-10`) run across both `float64` and `float32`, covering ISA/polar/stripDrag, Wagner lag, Morrison/Magnus, Glauert/VRS inflow, 1188-case bounded-bisection BEMT, strip roll damping $C_{l_p}$, Lanchester constant-$\alpha$ phugoid (<1%) + free 6-DoF regression + `tailInc=0` finite departure, end-to-end `PhysicsWorld[T].step()` quadrotor hover/IGE/yaw + terminal velocity + substep invariance + sleep/destroy, adversarial parameter sweeps, and bit-exact `S == T1 == T4 == T8` determinism across `soCanonical/soColoredScalar/soColoredSimd`.
   - `examples/flight_dynamics.nim`: 3 runnable demos (6-DoF glider phugoid, quadrotor in-ground-effect liftoff, Magnus curveball).
   - `benchmarks/bench_suite.nim`: Added `aerodynamics_world (T=1)` scene (glider + quadrotor + Magnus ball).
   - `tests/test_slice39_packaging_and_dedup.nim`: Updated Gate 4 Cartograph ledger to `43 total = 33 active src/ + 1 bench = 34 live-imported (79.1%), 9 deferred`.

---

## 2. Verification & Measured Results

All commands run on Nim 2.4.4 (Linux amd64):

- **`nimble test`:** **49/49 test suites PASS** (`732 [OK]`, `0 [FAILED]`, exit code `0`).
- **`tests/test_slice48_aerodynamics.nim` under `-d:release --mm:orc`:** All 10 gates PASS on both `float64` and `float32`.
- **`nimble examples`:** **9/9 examples PASS** (exit code `0`), including `examples/flight_dynamics.nim`:
  - 6-DoF glider phugoid (10 s): `pos=(155.0, 496.8, 0.0) m, speed=15.18 m/s`
  - Quadrotor IGE liftoff (2 s): `y=1.239 m, vy=0.423 m/s`
  - Magnus curveball (0.5 s): `x=17.71 m, y=0.62 m, lateral break z=-0.631 m`
- **`nimble verify_pkg`:** **ALL 3 MODES PASS** (local `nimble install`, git-URL `nimble install`, `nimble develop`) with external consumer `import nim_physics` + `step()`.
- **`nimble bench_allocs` (`-d:release -d:nimAllocStats --mm:arc`) & ORC parity (`-d:release --mm:orc`):**
  - `aerodynamics_world (T=1) | f32`: `3.2253 ms/step` (`310.1 Hz`), **`0.00` allocs/step**, hash `28BE46D1DA999580` (ARC == ORC bit-exact)
  - `aerodynamics_world (T=1) | f64`: `6.6989 ms/step` (`149.3 Hz`), **`0.00` allocs/step**, hash `4F69566617EBEDA2` (ARC == ORC bit-exact)

---

## 3. Cartograph Reuse & Extraction Ledger

- **Searched:** `.cartograph/departments/` (no physics department) and `.cartograph/library/` (42 universal widgets; no aerodynamics, rotorcraft BEMT, atmosphere, or scalar root-finding widget existed).
- **Reused:** `universal-fp-state-hash-nim` (indirectly via `StateHasher` for `hashAeroSystem`).
- **Extracted & Checked In:** `universal-aerodynamics3d-nim` v1.0.0 -> `.cartograph/library/universal/universal-aerodynamics3d-nim`, installed in `cg/universal_aerodynamics3d_nim/` and live-imported by `src/nim_physics/fields/aerodynamics.nim`.
- **Gate 4 Ledger:** `43 total = 33 active src/ + 1 bench = 34 live-imported (79.1%), 9 deferred`.

---

## 4. Open Questions & Next Focus

- **Cycle 192 (Slot 0 — Odd Hardening & Usability Track -> Build Slice 49):** Tackle the remaining 9 deferred Cartograph shadow widgets (Wave 3 deduplication) or aerodynamics hot-path optimization / external NACA airfoil & rotorcraft experimental dataset validation.
