# Note 231 — Cycle 230 (Slot 2, Build Slice 58 Pre-Flight Spec Freeze): Ship Propulsion & Maneuvering — Coupling Inside Marine, MMG Hull Model, KVLCC2 Reference Prototype, PROP Snapshot Chunk

- **Cycle:** 230 (Slot 2 — Pre-Flight Spec Freeze; Even Creative Physics Exploration Track -> Build Slice 58)
- **Date:** 2026-12-27
- **Slot check:** `vault/CYCLE_STATE.json` read `cycle = 230`; 230 mod 4 = 2 -> Slot 2. Build is Cycle 231 (Slot 3).
- **Housekeeping:** the Cycle 229 run had written note 230 and bumped `cycle` to 230 but had not committed; this wake committed that work first (`16c202a`). A `nimble test` started by that run (15:57 EST) was still running during this wake and was left alone.
- **Prototypes (vault/prototypes, not in src):**
  - `cycle230_maneuvering_3dof_prototype.nim` (+ `_output.txt`): generic 100 m hull built only from B4-70 propeller + blended slipstream rudder + cross-flow strips + slender-body sway lift + Kirchhoff added mass. f64/f32, ARC and ORC outputs byte-identical.
  - `cycle230_kvlcc2_mmg_reference.nim` (+ `_output.txt`): KVLCC2 L7 MMG 3-DOF reference (RK4), original MMG rudder inflow vs note-230 unified slipstream, f64/f32.
- Nothing pushed; no messages sent; `.cartograph/` not modified.

---

## 1. Coupling mechanism — FROZEN: evaluate propulsion inside `stepMarineSubstep`

Code read this cycle (`src/nim_physics/dynamics/world.nim`, 6,872 lines):
- `integrateBodyForces` (L1528) adds `(gravity + force*invMass)*h` and `invInertiaWorld*torque*h`, then damping.
- `stepPreSolveFieldsSubstep` (L6106) runs EM -> aero -> vehicles -> orbital -> marine, after `integrateBodyForces` (L6284/6562/6631).
- `stepMarineSubstep` (L5224) builds `fHydro/tauHydro` (buoyancy, Froude-Krylov, Morison, diffraction, Prony radiation), then: sleeping bodies wake on the net wrench `fHydro + fGrav + fExt` (Trap #2); with added mass it solves `(M + A_eff) dnu = (fHydro + fGrav + fExt [+ Kirchhoff]) h` from the pre-integration velocity `vEval` (L5435); without added mass it adds `fHydro*invM*h` (L5446).

**Decision:** add the propulsion wrench to `fHydro/tauHydro` right after the Prony radiation block (before the `last*` telemetry writes and the sleep check). Consequences, all read off the code above:
1. With added mass, the propulsion load enters the same rhs as `fExt`, so it is divided by `M + A_eff` (the S58-9 accumulator value 1.242185 m/s for the note-230 sphere, not the impulse value 1.863277).
2. Without added mass it enters as `fHydro*invM*h`, identical to a force in the accumulator for that substep. No one-substep delay and no lost final substep (the note-230 trap does not arise).
3. A sleeping hull with a commanded shaft wakes through the existing net-wrench check.
4. Velocities used by propulsion are `vEval/wEval` (same as Morison), i.e. pre-integration when added mass is on.
5. The user's `applyForce` accumulator is never touched (no add/remove bookkeeping).
6. Restriction: a propeller/rudder/hull-model can only attach to a body that is already a marine body; `attachPropeller` etc. raise `ValueError` otherwise. This is acceptable because thrust needs water.

Not probed with a temporary engine edit this cycle; items 1–2 follow from the code and are what gate S58-9 tests in the build.

---

## 2. Hull maneuvering model — FROZEN: MMG derivatives primary, cross-flow strips optional

### 2.1 Negative result from the generic-hull prototype
With only physics-derived hull terms (cross-flow strips C_D = 0.8, slender-body sway lift Y = -½ρπd²Uv, Kirchhoff Munk moment, no hull yaw derivative), the 100 m hull was directionally unstable and unrealistic (all values from `cycle230_maneuvering_3dof_prototype_output.txt`, f64):

| hull yaw term | 35° AD/L | TD/L | steady drift | U/U0 | 10/10 zig-zag overshoots |
|---|---|---|---|---|---|
| none | 1.9881 | 1.1239 | 52.287° | 0.1158 | 189.05°, 31.25° |
| N_r = -0.25·½ρπd²UL²·r (assumed) | 2.7315 | 1.9290 | 48.064° | 0.1507 | 37.72°, 44.31° |

Ship particulars and the extra N_r term are engineering assumptions, so these numbers only show that the strip-only model is not enough. Other rows of that prototype were sound: self-propulsion converged (u* = 7.16642 m/s, residual (1-t)T-R = 2.0e-4 N f64, 34.5 N f32); port/starboard mirror exact to printed digits; crash stop finite with u_R in [-3.6688, 7.2402] m/s and max per-step thrust change 14.14 kN (dt 0.05 s, shaft lag 5 s); 0/8177 non-finite forces over u ∈ [-8,8], n ∈ [-3,3], δ ∈ [-90°,90°].

### 2.2 MMG reference (external parameter set)
Source: **ShipMMG** `tests/test_mmg_3dof.py`, fixture `ship_KVLCC2_L7_model` (https://raw.githubusercontent.com/ShipMMG/shipmmg/main/tests/test_mmg_3dof.py, read this cycle): KVLCC2 L7 model, L = 7.00 m, B = 1.27, d = 0.46, ∇ = 3.27 m³, x_G = 0.25 m, D_P = 0.216, H_R = 0.345, A_R = 0.0539; t_P 0.220, w_P0 0.40, m'_x 0.022, m'_y 0.223, J'_z 0.011, t_R 0.387, x'_R -0.500, a_H 0.312, x'_H -0.464, γ_R 0.395 (β_R<0) / 0.640 (β_R>0), l'_R -0.710, x'_P -0.690, ε 1.09, κ 0.50, f_α 2.747; k0 0.2931, k1 -0.2753, k2 -0.1385; R'_0 0.022, X'vv -0.040, X'vr 0.002, X'rr 0.011, X'vvvv 0.771; Y'v -0.315, Y'r 0.083, Y'vvv -1.607, Y'vvr 0.379, Y'vrr -0.391, Y'rrr 0.008; N'v -0.137, N'r -0.049, N'vvv -0.030, N'vvr -0.294, N'vrr 0.055, N'rrr -0.013. Turning test there: n = 17.95 rps, u0 = 2.29·0.512 m/s. These follow the MMG standard method (Yasukawa & Yoshimura 2015; paper itself not read, abstract only per note 229).

Our RK4 reimplementation (h = 0.01 s, u0 = 1.179 m/s, n = 17.95 rps; rudder rate 15.8°/s = 2.32°/s full scale × √(320/7), Froude scaling — my choice):

| case | AD/L | TR/L | TD/L | drift | U/U0 |
|---|---|---|---|---|---|
| +35°, rate-limited | 2.5584 | 1.0978 | 2.7022 | +19.372° | 0.5582 |
| −35°, rate-limited | 2.4334 | 0.9936 | 2.4605 | −20.476° | 0.5165 |
| +35°, instant | 2.3712 | 1.0855 | 2.6830 | | |
| −35°, instant | 2.2485 | 0.9813 | 2.4419 | | |

- 10°/10° zig-zag overshoots: 4.678°, 12.174° (L/V = 5.9 s, so IMO MSC.137(76) limits are 10° first and 25° second; both inside).
- **Unified slipstream == original MMG** to every printed digit in every case above (Q1 regime), f64 and f32.
- h-halving (0.005 s): AD/L 2.5588, TD/L 2.7021 (time-step converged to < 0.02%).
- At t = 0 the straight-run du/dt is +0.02306 m/s², so u0 = 1.179 m/s is not the self-propulsion point for n = 17.95; the turn starts slightly accelerating.
- Port/starboard asymmetry comes from the two γ_R values (MMG's propeller-induced asymmetry), not from numerics.
- **External comparison (reported, not gated):** the SIMMAN/ITTC KVLCC2 search excerpt in note 229 gives AD/L ≈ 2.97–3.07 and TD/L ≈ 3.09–3.28. Our MMG run is shorter by roughly 14–18% (starboard). Possible causes not checked: initial speed/self-propulsion point, rudder rate, model vs full scale, or a sign/convention slip on my side. The original Yasukawa & Yoshimura 2015 Table and their simulated trajectory should be read before this becomes a gate (open question below).

### 2.3 Frozen hull model
- `HullMmgCoeffs[T]` with all 20 nondimensional derivatives above, `lpp`, `draft`, `xG` (CoM ahead of midship), body-frame axes (`fwdAxis`, `upAxis`; lateral = up × fwd). Wrench is horizontal-plane only (surge, sway, yaw about the up axis), applied about the CoM: v_m = v_G − x_G r; N_G = N_m − x_G·Y_m.
- Optional `HullCrossFlow[T]` strips (low-speed/large-drift term, off by default) — kept because MMG regressions are only valid near cruise speed.
- When an MMG hull is attached, Morison surge/sway/yaw drag on that body should be zero to avoid double counting R'_0; the build adds a doc warning and test S58-10 checks that attaching MMG with Morison zero reproduces the reference.
- Added masses m_x, m_y, J_z are **not** in `HullMmgCoeffs`; they belong to the marine body's existing 6×6 added-mass matrix (diag entries), so Kirchhoff/Munk terms come from the existing solve.

---

## 3. Snapshot & determinism policy — FROZEN
- New NPHY v2 chunk **`PROP`**, `SnapshotSubsystem.ssPropulsion` = bit 3 (after `ssMooring` bit 2, `snapshot.nim` L83–85). Encoded: all specs (propellers, rudders, hull models, strips) and state (actual rps, actual rudder angle, commanded rps/angle, last thrust/torque/u_R/F_N telemetry). Scratch rebuilt. Limits: `maxPropellers`, `maxRudders`, `maxHullModels` (1,048,576 each like `maxMarineBodies`).
- v1 rigid-only worlds unchanged; a world with propulsion but no marine system is impossible (attach requires a marine body).
- `hashPropulsionSystem` folded into the world state hash after marine.
- Gate S58-8: snapshot mid-crash-stop, restore into a fresh world, continue 600 steps: bit-identical hash vs uninterrupted run, f64 and f32.

---

## 4. Frozen API

### 4.1 NEW widget `universal-marine-propulsion3d-nim` v1.0.0 (pure functions, no world types)
```nim
type
  PropellerCoeffs4Q*[T] = object
    aT*, bT*, aQ*, bQ*: array[21, T]          ## CT/CQ Fourier in beta
  PropellerCurveKind* = enum pcFourier4Q, pcQuadraticKT
  PropellerCurve*[T] = object
    case kind*: PropellerCurveKind
    of pcFourier4Q: fourier*: PropellerCoeffs4Q[T]
    of pcQuadraticKT: k0*, k1*, k2*: T        ## KT = k0 + k1 J + k2 J^2 (Q1 only; torque 0)
  PropellerEval*[T] = object
    thrust*, torque*, beta*, ct*: T
  HullMmgCoeffs*[T] = object
    lpp*, draft*, xG*: T
    r0*, xvv*, xvr*, xrr*, xvvvv*: T
    yv*, yr*, yvvv*, yvvr*, yvrr*, yrrr*: T
    nv*, nr*, nvvv*, nvvr*, nvrr*, nrrr*: T
  RudderMmgCoeffs*[T] = object
    area*, fAlpha*, tR*, aH*, xHdash*, xRdash*, lRdash*, gammaMinus*, gammaPlus*: T
    eps*, kappa*, etaRatio*, blendCosBeta*: T  ## etaRatio = Dp/H_R; blend default 0.1

func b4_70Coeffs*[T](): PropellerCoeffs4Q[T]   ## Smogeli 2006 Table A.3
func evalPropeller*[T](c: PropellerCurve[T]; va, n, d, rho: T): PropellerEval[T]
func effectiveWake*[T](wP0, beta, xPdash, rDash: T): T          ## wP0 * exp(-4 (beta - x'_P r')^2)
func rudderSlipstreamUR*[T](va, uR0, n, thrust, d, rho, kappa, etaRatio, eps, blendCosBeta: T): T
func evalRudderMmg*[T](c: RudderMmgCoeffs[T]; rho, uR, U, betaDash, rDash, delta: T): tuple[x, y, n, fN, alphaR: T]
func evalHullMmg*[T](c: HullMmgCoeffs[T]; rho, u, vm, r: T): tuple[x, y, nMid: T]
func evalCrossFlowStrips*[T](rho, cd, draft, lpp: T; nStrips: int; v, r: T): tuple[y, n: T]
func kvlcc2L7Hull*[T](): HullMmgCoeffs[T]                       ## ShipMMG fixture values
func kvlcc2L7Rudder*[T](): RudderMmgCoeffs[T]
```
Notes: `evalPropeller` with `pcQuadraticKT` and n = 0 returns zero thrust (no NaN). All functions are allocation-free and generic over `T: SomeFloat`.

### 4.2 World integration (`src/nim_physics/fields/propulsion.nim` + world.nim)
```nim
type
  PropellerHandle* = distinct int32
  RudderHandle* = distinct int32
proc attachPropeller*[T](w: var PhysicsWorld[T]; body: BodyHandle; localPos, axis: Vec3[T];
    diameter, wP0, tP, xPdash: T; curve: PropellerCurve[T]; shaftTau: T = T(0)): PropellerHandle
proc attachRudder*[T](w: var PhysicsWorld[T]; body: BodyHandle; prop: PropellerHandle; c: RudderMmgCoeffs[T];
    maxAngle: T = T(35)*T(PI)/T(180); maxRate: T = T(0)): RudderHandle    ## prop may be NoPropeller
proc attachHullMmg*[T](w: var PhysicsWorld[T]; body: BodyHandle; c: HullMmgCoeffs[T]; fwdAxis, upAxis: Vec3[T])
proc attachHullCrossFlow*[T](w: var PhysicsWorld[T]; body: BodyHandle; cd: T; nStrips: int)
proc setPropellerRps*[T](w: var PhysicsWorld[T]; p: PropellerHandle; rps: T)
proc setRudderAngle*[T](w: var PhysicsWorld[T]; r: RudderHandle; delta: T)
func propellerThrust*[T](w: PhysicsWorld[T]; p: PropellerHandle): T
func propellerRps*[T](w: PhysicsWorld[T]; p: PropellerHandle): T
func rudderAngle*[T](w: PhysicsWorld[T]; r: RudderHandle): T
func rudderNormalForce*[T](w: PhysicsWorld[T]; r: RudderHandle): T
func rudderInflow*[T](w: PhysicsWorld[T]; r: RudderHandle): T
```
- Thrust acts along the world-rotated shaft axis at `localPos` (so an off-centre shaft yields a yaw/roll moment). Rudder and MMG hull wrenches act in the horizontal body plane.
- Shaft: first-order lag `n += (cmd - n)·h/(tau + h)` per substep (tau = 0 -> instant). Rudder: rate-limited per substep, clamped to ±maxAngle.
- Evaluated per marine body inside `stepMarineSubstep` (§1) using per-body index lists rebuilt on attach; no allocations in steady state. `stepParallel` is unaffected because pre-solve fields already force the serial/team path (`canRunIslandParallel`).

---

## 5. Frozen gates (all through `PhysicsWorld[T].step()` unless marked widget; f64 and f32; serial and `stepParallel`)
- **S58-1 (widget)** B4-70: K_T(0) = 0.4451, K_Q(0) = 0.06660, reverse bollard |K_T| = 0.3471, |K_Q| = 0.06280 (4 s.f.); bollard pull 490.8 kN at D = 4 m, n = 2.05 rps, ρ = 1025.
- **S58-2** Bollard pull, hull held by fixed joint: thrust telemetry 490.8 kN ±0.1%; steady joint reaction = (1−t_P)·T ±1%.
- **S58-3** Self-propulsion convergence on a marine box hull with MMG R'_0: steady surge residual |(1−t_P)T − R| / T < 1e-3 (f64), < 1e-2 (f32).
- **S58-4** KVLCC2 L7 35° turning on a 6-DOF marine body (box hull 7.00 × 1.27, draft 0.46 by buoyancy, added-mass diag from m'_x, m'_y, J'_z): AD/L and TD/L within 3% of the 3-DOF reference in §2.2 for each side (+35°: 2.5584 / 2.7022; −35°: 2.4334 / 2.4605) with roll/pitch free; port/starboard mirror exact (rel < 1e-9 f64) when γ_R⁻ = γ_R⁺.
- **S58-5** KVLCC2 10°/10° zig-zag: overshoots within 1° of 4.678° / 12.174°.
- **S58-6** Crash stop (n: +→−, shaft tau > 0): thrust and u_R finite every substep; max per-substep thrust change bounded (no jump > 2% of bollard thrust per substep at tau = 5 s scaled); vessel reaches u ≤ 0; bollard u_R = 5.22866 (ahead) / −3.76254 (reverse) m/s for the note-230 parameter set (widget).
- **S58-7** Propeller against mooring: moored hull at bollard reaches line tension equal to (1−t_P)T within 2% at steady state.
- **S58-8** Determinism: serial == stepParallel 1/4/8 threads (hash), ARC == ORC, zero steady-state allocations; snapshot/restore mid-crash-stop bit-identical (§3).
- **S58-9** Coupling: constant-thrust propeller on the note-230 submerged sphere -> Δv = 1.242185 m/s (added mass on) and 1.863277 m/s (off) ±1e-5; substeps 1/2/4/8 agree; a user `applyForce` on the same body is unchanged.
- **S58-10** Unified slipstream == original MMG u_R in Q1 (rel < 1e-12 f64) over u ∈ (0, 20] m/s; MMG hull + Morison zero reproduces the 3-DOF reference straight-line acceleration (+0.02306 m/s² at t = 0) within 1%.
- **S58-A (adversarial sweep)** n through zero and sign changes, V_a sign changes, J -> 0, windmilling T < 0 with n > 0, V_a²+q near 0, rudder ±35°…±90° with reversed u_R, rate limits, w_P0 ∈ [0, 0.5), t_P extremes, partial emergence (hull lifted to 25% submergence), substeps 1/2/4/8, both precisions: no NaN/Inf, no velocity blow-up (|v| < 50 m/s), per-substep u_R step across n = 0 < 0.01 m/s for Δn = 1e-4 rps.

**Example:** `examples/ship_turning_circle.nim` (KVLCC2 L7 turning + crash stop, prints AD/TD). **Benchmark rows:** propulsion eval cost per body per substep; 100 hulls × (1 propeller + 1 rudder + MMG) step time at 1/4/8 threads.

---

## 6. Cartograph (read-only this cycle)
- `.cartograph/library/universal` has 48 entries; recursive case-insensitive grep of library + departments for propell|rudder|maneuv|manoeuv|mmg: 0 files. No reusable widget exists.
- Build plan: NEW `universal-marine-propulsion3d-nim` v1.0.0 (§4.1) via `cartograph create` -> validate -> checkin, installed into `src/cg/` and imported by `fields/propulsion.nim` (no shadow copy). Reuse: `universal-marine-hydro3d-nim` (host marine system), `universal-mooring-cable3d-nim` (S58-7), `universal-curve-validation-nim` (test-side curve checks). Not reused: `universal-aerodynamics3d-nim` `evalAirfoil360` (note 230 §3).

---

## 7. New open questions
1. Read Yasukawa & Yoshimura (2015) tables/trajectories (or SIMMAN 2008/2014 KVLCC2 free-running data) to explain the 14–18% short AD/TD of our MMG reference vs the SIMMAN excerpt, then turn the external comparison into a gate.
2. MMG hull terms in reverse surge (u < 0) for crash stop: MMG regressions assume u > 0; the build will clamp U-based nondimensionalisation and use cross-flow strips at low speed, but a four-quadrant hull model (e.g. Delefortrie) is the proper fix.
3. Clarke-type regression for linear derivatives when no captive data exist (table not read this cycle; MDPI J. Mar. Sci. Eng. 13(12) 2399 reviews these and reports large errors for modern hulls).
