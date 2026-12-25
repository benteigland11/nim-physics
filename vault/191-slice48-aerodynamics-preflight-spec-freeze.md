# Cycle 190 (Slot 2 — Pre-Flight Spec Freeze for Build Slice 48): 3D Aerodynamics, Forward-Flight BEMT, VRS Inflow & PhysicsWorld Coupling

- **Cycle:** 190 (Slot 2 of 4 — Pre-Flight Spec Freeze)
- **Date:** 2026-12-25 (UTC-6) / 2026-12-25 UTC
- **Track:** Even Creative Physics Exploration -> Build Slice 48
- **Predecessors:** Note 189 (`189-slice48-aerodynamics-blade-element-and-flight-dynamics.md`, Cycle 188 Slot 0), Note 190 (`190-slice48-aero-world-coupling-and-forward-bemt.md`, Cycle 189 Slot 1)
- **Pre-flight prototypes:** run only in `/tmp/c190/` (not committed; no untracked files left in the repo). Nim 2.4.4, `-d:release --mm:arc`, `float64` and `float32`.
- **Status:** Slice 48 spec FROZEN. Slot 3 (Cycle 191) builds it.

---

## 1. Baseline Re-run

`vault/prototypes/cycle189_aero_scenarios.nim` was recompiled and re-run unchanged. Every headline number in Note 190 reproduced exactly, including the `float32` trap: axial descent $V_z/v_h = -2.5$ takes `iters=200` in `float32` vs `10` in `float64`; glider `tailInc=-7 deg` gives `period=8.1014 s`, `alphaMean=13.928 deg`; quadrotor hover hashes `643B74757C899750` (`f64`) / `451E95808A8BABA3` (`f32`).

---

## 2. Resolution of Note 190 Traps

### 2.1 Trap #1 — rotor inflow iteration count (RESOLVED, but the proposed fix is insufficient)

Note 190 proposed `when T is float32: T(1e-4) else: T(1e-6)`. A 546-case sweep ($V_z/v_h \in [-4, 0.5]$, $\mu \in \{0, 0.05, 0.1, 0.2, 0.3, 0.5\}$) shows that this does not meet the "<= 15 iterations" target:

| Solver | Precision | Max iterations (or g-evaluations) | Notes |
|---|---|---:|---|
| Relaxed fixed point, tol `1e-6` | `f64` | `73` at $V_z/v_h=-2.80$ | genuinely slow contraction, not roundoff |
| Relaxed fixed point, tol `1e-6` | `f32` | `200` (cap) at $V_z/v_h=0.45$ | last-digit limit cycle `3.82140/3.82141` |
| Relaxed fixed point, tol `1e-4` | `f32` | `45` at $V_z/v_h=-2.80$ | max rel $v_i$ diff vs tight reference `2.597e-4` |
| Warm-started fixed point | `f64` / `f32` | `47` / `34` | mean `10.71` / `6.63` |
| **Bounded bisection on $f(v_i) = v_i - g(v_i)$** | `f64` / `f32` | **`54` / `26` g-evals** (707 cases); **`60` / `32`** (1188-case wider sweep) | fixed count, deterministic |

**Frozen decision:** replace the relaxed fixed-point loop with **bounded bisection** on the inflow residual.

- $g(v_i)$ = disk inflow implied by the blade-element thrust at that $v_i$: $v_h = \sqrt{\max(T_{BE},0)/(2\rho A)}$, $g = v_h\,\bar v(\bar v_z, \bar v_x)$ from §3.2. If $T_{BE} \le 0$, $g = 0$.
- Bracket $v_i \in [-0.5\,\Omega R,\; 4\,\Omega R]$. Scan 48 equal intervals for the first sign change of $f$ from $f \le 0$ to $f \ge 0$; bisect that bracket for a **fixed** `52` iterations (`f64`) / `24` (`f32`).
- Verified: 707 cases, `multiRoot=0`, `unbracketed=0`; 1188-case sweep ($V_z/v_h \in [-5, 1.5]$, $\mu \in [0, 1]$, $\Omega \in \{50, 200, 600\}$), `unbracketed=0`, `NaN=0`. Agreement with the relaxed fixed point: max rel `1.487e-6` (`f64`), `6.181e-6` (`f32`).
- 3 scan steps were flagged as slightly non-monotone (tolerance `1e-3 * tip`); no extra roots were found, and the first-sign-change scan still returned the physical root.
- **Stopped rotor:** $\Omega = 0$ and $\Omega = 10^{-3}$ with a $5\,\text{m/s}$ wind were `bracketed=false` because the bracket collapses with tip speed. Frozen fallback: if $\Omega R \le v_{eps}$ (see §4), skip the solve, set $v_i = 0$, and evaluate blade elements once at the wind velocity. Loads stayed finite in the prototype ($T=0.26247$, $Q=0.00354$ at $\Omega=0$).
- Density sweep $\rho \in \{0.3, 0.6, 1.0, 1.225, 2.0\}$: hover $v_i = 5.3192$ unchanged and $T/\rho = 44.4446$ constant, as momentum theory requires.

### 2.2 Trap #2 — glider trim (RESOLVED; Note 190's diagnosis was a measurement artifact)

The Note 190 statistic `alphaMean=13.928 deg` added `alphaTrim` twice. In `runGlider`:

```nim
let alpha = arctan2(-vb.y, vb.x) + alphaTrim
...
result.alphaMeanDeg = mA * 180 / PI
```

`alphaTrim = 7.009 deg`, and the logged true angle of attack is `alpha=6.82..7.02 deg`. The glider was **already in attached flow**, well below the $15^\circ$ stall.

The suggested remedy `tailInc ~ -2.5 deg` is rejected. Tail-incidence sweep (`f64` and `f32` identical to printed precision):

| tailInc | vy-crossing period | pitch range | outcome |
|---|---:|---:|---|
| `-7 deg` | `8.1014 s` | `4.63 deg` | stable, attached |
| `-5 deg` | `9.4633 s` | `18.72 deg` | |
| `-2.5 deg` | `13.3666 s` | `52.17 deg` | large pitch excursions |
| `0 deg` | none | `93.84 deg` | departs, `yEnd ~ -6350 m` |

**Second finding — the free 6-DoF phugoid does not match Lanchester within 3%.** After settling 120 s and perturbing speed by +3%, speed-peak periods at `tailInc=-7 deg`: `7.9917 s` vs Lanchester $\sqrt{2}\pi V_s/g = 7.0010\,\text{s}$ at settled $V_s = 15.4532\,\text{m/s}$ (rel. `14.2%`). Checks that isolate the cause:

- Point-mass phugoid with the same trim speed: dragless `7.0015 s`; with the measured $C_D \approx 0.0178$, speed-peak period `7.0030 s`. Drag changes the **vy-crossing** interval (`7.3260 s`) because the mean glide slope biases zero crossings, but not the speed-peak period.
- Same 6-DoF model with pitch slaved to flight-path angle plus the settled $\alpha$ (constant $\alpha$): speed-peak period `7.0250 s` vs `7.0169 s` (`relErr ~ 1.2e-3`).
- Free 6-DoF: `7.9917 s`, while true $\alpha$ varies only within `[6.78, 7.00] deg`.

So the gap comes from pitch/short-period coupling in the free 6-DoF model, not from drag or trim. Also, the period depends on tail incidence (`-9 deg`: `7.058 s` vs `6.510 s`; `-11 deg`: `6.392 s` vs `5.732 s`), and vy-crossing periods drift as the glide loses energy (`8.087 -> 8.203 s`).

**Frozen decision:**
- Keep `tailInc = -7 deg` as the attached-flow trim. Report true $\alpha$ **without** adding `alphaTrim`.
- **Lanchester gate (S48-7a):** constant-$\alpha$ reference — either the point-mass integrator or the 6-DoF glider with pitch slaved to $\gamma + \alpha_0$ — period from speed peaks, `relErr < 1%` vs $\sqrt{2}\pi V_s/g$ using the settled speed. Prototype: `~0.1%`.
- **Free 6-DoF gate (S48-7b):** regression + physics checks, not a 3% Lanchester match: speed-peak period within `2%` of the prototype `7.9917 s` (`f64`) — this is a regression value measured here, not a published benchmark — true $\alpha$ stays in $[5^\circ, 9^\circ]$, pitch range bounded, all states finite, and the oscillation persists for >= 4 periods.
- Separate high-$\alpha$ adversarial gate: `tailInc = 0` departure must stay finite (no NaN) through the Viterna post-stall polar.

### 2.3 Trap #3 — per-substep coupling vs force accumulation (RESOLVED)

Live `world.nim` facts:
- `integrateBodyForces` (line 1505) adds `force * invMass * h` every substep.
- `sims[i].force` / `torque` are cleared only in `finishStepPostSolve` (lines 2955–2966), i.e. at the end of the step.
- `stepEmSubstep` runs **after** `integrateBodyForces` at all 7 sites.

Live check (`/tmp/c190/force.nim`, zero gravity, `substeps=4`, `dt=1`, unit force, mass 1): applying the force once before `step` gave `vx=1.000000`; applying it 4 times gave `vx=4.000000`. A force added inside every substep would therefore be multiplied by the substep count. A force added after `integrateBodyForces` on the last substep would be cleared before it is ever integrated.

**Frozen decision:** `stepAeroSubstep(h)` does **not** use the force accumulator. It applies impulses directly to velocity:
$$\Delta \mathbf{v} = \mathbf{F}_{aero}\, h\, m^{-1}, \qquad \Delta \boldsymbol{\omega} = \mathbf{I}^{-1}_{world}\, \boldsymbol{\tau}_{aero}\, h$$
through the existing `applyImpulse` (line 506) and `applyAngularImpulse` (line 763), or the equivalent direct arena writes used by `stepEmSubstep`. Each substep's aerodynamic impulse is applied exactly once, and nothing is left in the accumulator to be cleared. Placement: immediately after `integrateBodyForces` and beside `stepEmSubstep`, so the impulse enters the velocity before the constraint solve of the same substep. Consequence to document: linear/angular damping, which is applied inside `integrateBodyForces`, acts on the aerodynamic impulse one substep later. With the default zero damping this is exact.

Wagner travel uses the substep $h$: $\Delta s = 2 V h / c$.

---

## 3. Additional Defects Found in the Slot 1 Prototype (frozen fixes)

1. **Post-stall drag discarded by the strip loop.** `evalAirfoil360` returns the full polar $C_D$, but the strip code replaces it with `cd0 + sigma * cl^2/(pi e AR)`. Measured (`cd0=0.01`, AR 8, e 0.9):

| alpha | polar $C_D$ | strip-recomputed $C_D$ |
|---|---:|---:|
| 5° | 0.0181 | 0.0181 |
| 16° | 0.0929 | 0.0763 |
| 30° | 0.3114 | 0.0492 |
| 60° | 0.9393 | 0.0270 |
| 90° | 1.2540 | 0.0100 |

   **Fix:** $C_D = C_{D,polar}(\alpha) - (1 - \sigma_{GE})\, C_{D,i,attached}$, where $C_{D,i,attached} = C_L^2/(\pi e AR)$ only inside the attached branch and $0$ outside it. Far from the ground ($\sigma = 1$) this returns the polar exactly; in ground effect only the attached induced drag is reduced (Wieselsberger 1921).
2. **Rotor hub loads dropped.** `solveRotor` computes `yForce`, `rollMoment` and `pitchMoment`, but `applyAero` applies only thrust, H-force and shaft torque. **Fix:** apply all six hub loads (§4.4).
3. **Spin direction ignored by the rotor solver.** It is called with `abs(a.omega)`, so a clockwise rotor is solved as if it were counter-clockwise, and its advancing side is on the wrong side. **Fix:** evaluate the blade elements with $|\Omega|$ in a rotor-fixed azimuth convention whose positive lateral axis is the advancing side, then map the lateral loads into body axes using $\operatorname{sign}(\Omega)$. That mapping flips the body-frame Y-force and hub roll moment for clockwise rotors and leaves thrust, H-force and pitch moment unchanged. A direct negative-$\Omega$ substitution inside the existing loop is **not** equivalent: a scratch check that negated $\Omega$ and also forced the tangential-force sign produced negative thrust (`-133.9 N` at $\mu=0.1$), because $\phi = \operatorname{atan2}(U_P, U_T)$ and the $360^\circ$ polar already encode reversed flow. Slot 3 must verify the mapping by comparing $+\Omega$ and $-\Omega$ runs of the same rotor in body axes: $Y$ and $M_{roll}$ change sign, $T$, $H$ and $M_{pitch}$ do not. This mapping was specified, not yet verified numerically.
4. **Wagner state starts at zero,** which gives the impulsive $1 - A_1 - A_2 = 0.5$ circulatory start. With zero initial state the Wagner glider still flew, but its vy crossings shifted (`8.165 s` first interval). **Fix:** `initWagnerSteady(alpha0)` sets $y_k = A_k \alpha_0$; the step-response test explicitly starts from zero.
5. **Hover model differs between slots.** Slot 0 local annular BEMT hover thrust `63.655 N` vs Slot 1 uniform-disk inflow `54.4447 N` for the same rotor. **Fix:** Slice 48 uses one model everywhere — uniform Glauert disk inflow coupled to the azimuthal blade-element sum, with Prandtl tip loss on the blade-element lift. The Slot 0 annular result is not an acceptance value. The acceptance hover value is the Slot 1 model: `T=54.4447 N`, `Q=1.91594 Nm`, `vi=5.3192 m/s` (`f64`).

---

## 4. Frozen Model Equations

### 4.1 Atmosphere
ISA 1976 as in Note 189 §3.1, altitude clamped to $[-1000, 20000]$ m; Sutherland viscosity $\mu = 1.458\times10^{-6} T^{3/2}/(T + 110.4)$. Reference values: $\rho(0) = 1.225000$, $\rho(11000) = 0.363918\,\text{kg/m}^3$.

### 4.2 Airfoil polar
$C^0$ $360^\circ$ polar of Note 189 §3.2 (thin-airfoil attached branch with Prandtl finite-wing slope, Viterna–Corrigan 1982 post-stall, mirrored reversed flow, $c/4$ moment). Unchanged.

### 4.3 Wagner lag
R. T. Jones (1940) two-pole approximation, exact exponential update of Note 189 §3.3, with $\Delta s = 2Vh/c$ per substep. Applied only while $|\alpha| < \alpha_s$.

### 4.4 Rotor
- Disk inflow ratio $\bar v(\bar v_z, \bar v_x)$: Glauert momentum root by bounded bisection outside the VRS envelope; Johnson (2005, NASA/TP-2005-213477) baseline inside it, with the $C^1$ smoothstep repair toward the lower boundary (Note 190 §2.1). $\bar v_x$ enters as $|\bar v_x|$.
- Inflow grid check, $v_x/v_h \in [0, 3] \times v_z/v_h \in [-6, 2]$, step 0.005: `NaN=0`, negative values `0`, range `[0.1521, 1.7709]`. Largest step `0.06825` (`f64`) / `0.06808` (`f32`) per $\Delta \bar v_z = 0.005$, at $\bar v_x = 0$, $\bar v_z = -2.005$. Inspection shows this is the steep but continuous axial windmill transition: $\bar v(-1.99, 0) = 1.02459$, $\bar v(-2.00, 0) = 1.00000$, $\bar v(-2.01, 0) = 0.90488$. Symmetry $\bar v(\bar v_z, \bar v_x) = \bar v(\bar v_z, -\bar v_x)$ held to `0`.
- Blade-element coupling: bounded bisection of §2.1, $N_r = 20$, $N_\psi = 72$.
- Hub loads: thrust $T$ along shaft, H-force opposite the in-plane hub velocity relative to air, Y-force perpendicular to it, shaft torque opposing spin, hub roll and pitch moments. Ground effect scales **thrust only**: Cheeseman–Bennett $1/[1 - (R/(4z))^2]$, $z$ clamped to $\ge 0.35R$, ratio denominator floored at 0.25.
- Autorotation check (axial, prototype): torque $Q$ = `1.9159` (hover), `1.1674` ($V_z/v_h=-2$), `-2.9836` (`-3`), `-0.2076` (`-4`), `5.6799` (`-6`), `12.7310` (`-8`). $Q < 0$ means the flow drives the rotor. The test asserts a sign change into the windmill region and finiteness; it does not assert a specific published autorotation curve, because no digitized curve was verified.

### 4.5 Bluff bodies
Overflow-safe Morrison (2013) $C_D(Re)$ and the Nathan (2008) / Sawicki–Hubbard–Stronge baseball $C_L(S)$, as in Notes 189–190. Zero relative speed: skip the body (no force), which avoids division by $\|v_{rel}\|$.

---

## 5. Frozen API

### 5.1 New widget `cg/universal_aerodynamics3d_nim/src/aerodynamics3d_lib.nim`
Zero dependencies, generic `T: SomeFloat`, no `PhysicsWorld` dependency, no heap allocation in evaluation kernels.

```nim
type
  IsaState*[T: SomeFloat] = object
    temperature*, pressure*, density*, speedOfSound*, dynViscosity*: T
  AirfoilPolar*[T: SomeFloat] = object
    clAlpha*, alphaZero*, alphaStall*, cd0*, cm0*, aspectRatio*, oswaldE*: T
  WagnerState*[T: SomeFloat] = object
    y1*, y2*: T
  RotorSpec*[T: SomeFloat] = object
    numBlades*: int
    radius*, rHub*, chord*, theta0*, twist*: T
    polar*: AirfoilPolar[T]
    nRadial*, nAzimuth*: int          # defaults 20, 72
  RotorHubLoads*[T: SomeFloat] = object
    thrust*, torque*, hForce*, yForce*, rollMoment*, pitchMoment*, vi*: T
    inflowEvals*: int
    reversedSamples*: int
    bracketed*: bool

func evalIsa1976*[T: SomeFloat](altitudeM: T): IsaState[T]
func sutherlandViscosity*[T: SomeFloat](tempK: T): T
func finiteWingLiftSlope*[T: SomeFloat](clAlpha2D, aspectRatio, oswaldE: T): T
func evalAirfoil360*[T: SomeFloat](p: AirfoilPolar[T]; alphaRad: T): tuple[cl, cd, cm: T]
func wieselsbergerGroundFactor*[T: SomeFloat](heightOverSpan: T): T
func stripDrag*[T: SomeFloat](p: AirfoilPolar[T]; alphaRad, cl, cdPolar, sigmaGE: T): T   # §3 item 1
func initWagnerSteady*[T: SomeFloat](alpha0: T): WagnerState[T]
func stepWagner*[T: SomeFloat](st: var WagnerState[T]; alpha34, ds: T): T
func glauertAxialInflowRatio*[T: SomeFloat](vzOverVh: T): T      # analytic climb / windmill branches
func diskInflowRatio*[T: SomeFloat](vzOverVh, vxOverVh: T): T    # Glauert + smoothed Johnson VRS
func prandtlTipLoss*[T: SomeFloat](numBlades: int; rNorm, sinPhi: T): T
func solveRotor*[T: SomeFloat](rs: RotorSpec[T]; omegaSigned, vxEdge, vzAxial, rho: T): RotorHubLoads[T]
func cheesemanBennettRatio*[T: SomeFloat](radius, height: T): T
func morrisonSphereCd*[T: SomeFloat](re: T): T
func baseballLiftCl*[T: SomeFloat](spinRatio: T): T
```

Widget-internal vector math is not needed; the library works in scalars plus caller-supplied components. If vector helpers are added they must use an `Aero` prefix so they cannot collide with `nim_physics` names.

### 5.2 Adapter `src/nim_physics/fields/aerodynamics.nim`
```nim
import cg/universal_aerodynamics3d_nim/src/aerodynamics3d_lib as aero_lib
```
```nim
type
  AeroKind* = enum akLiftingSurface, akRotor, akSphere
  AeroWindFn*[T: SomeFloat] = proc (p: Vec3[T]; t: T; ctx: pointer): Vec3[T] {.nimcall.}
  AeroAttachment*[T: SomeFloat] = object
    kind*: AeroKind
    body*: BodyHandle
    active*: bool
    # lifting surface: span, chord, incidence, nStrips, polar, tail arm/area/incidence/slope,
    #                  dihedral, control deflection, wagner flag, groundEffect flag
    # rotor: RotorSpec, signed omega, hubOffset, shaft axis (default body +y), groundEffect flag, lastVi
    # sphere: radius, magnus flag
    wagY1, wagY2: seq[T]          # allocated once at attach time, length nStrips
  AeroSystem*[T: SomeFloat] = object
    attachments*: seq[AeroAttachment[T]]
    wind*: AeroWindFn[T]          # nil => zero wind
    windCtx*: pointer
    rhoMode*: ...                 # constant rho, or ISA from world y
    groundY*: T
    time*: T

proc initAeroSystem*[T: SomeFloat](): AeroSystem[T]
func isActive*[T: SomeFloat](sys: AeroSystem[T]): bool      # any active attachment
proc addLiftingSurface*[T: SomeFloat](...): int
proc addRotor*[T: SomeFloat](...): int
proc addSphere*[T: SomeFloat](...): int
proc setWind*[T: SomeFloat](sys: var AeroSystem[T]; fn: AeroWindFn[T]; ctx: pointer)
proc stepAeroSubstep*[T: SomeFloat](w: var PhysicsWorld[T]; h: T)
func hashAeroSystem*[T: SomeFloat](h: var StateHasher; sys: AeroSystem[T])
```
- Wind uses `nimcall` plus a `pointer` context, so no closure environment is allocated.
- All `seq` storage (Wagner states, attachment list) is allocated at attach time. `stepAeroSubstep` must not resize anything.
- `src/nim_physics.nim` imports and exports `fields/aerodynamics`.

### 5.3 `PhysicsWorld[T]` coupling
- Add `aeroSystem*: AeroSystem[T]` to `PhysicsWorld[T]`, initialized in `initWorld`.
- Call `if w.aeroSystem.isActive(): w.stepAeroSubstep(h)` immediately after each `stepEmSubstep` block, at the 7 sites confirmed live: `step()` lines 5099, 5131, 5166, 5200; `substepTeamWorker` line 5440 (thread 0 only, same barrier pattern as EM); `stepParallel()` serial fallbacks lines 5791 and 5841.
- Island-parallel guard, line 5775: add `and not w.aeroSystem.isActive()`.
- `worldStateHash` (line 5901 area): `if w.aeroSystem.isActive(): hashAeroSystem(h, w.aeroSystem)`, hashing Wagner states, rotor `lastVi`, `omega`, control deflections and `time`. Worlds without aerodynamics keep identical hashes.
- Sleeping: an active attachment wakes its dynamic body when the applied impulse is nonzero, matching `applyForce`.
- Destroyed bodies: skip attachments whose `isBodyAlive` is false.
- Determinism: attachments evaluated in insertion order; fixed iteration counts; no thread-dependent reductions.

---

## 6. Cartograph Audit

- **Departments:** `.cartograph/departments/` contains only `woodworking` (a fabrication department, no physics widgets).
- **Library:** 42 widgets in `.cartograph/library/universal/`, 4 in `.cartograph/library/modeling/`, plus `modeling-sendcutsend-dfm-python`. `cg/` holds the same 42 `universal_*_nim` widgets.
- **Search 1** (`widget.json`): `rg -l -i "aero|wing|rotor|bemt|wind|drag|fluid|airfoil|atmosphere|magnus|turbulence|dryden|gust|flight|lift|inflow|bisection|root.?find|interpolat|wagner|glauert" .cartograph/library --glob widget.json`. Hits: `fluid-coupling3d` (drag), `rheology3d` (drag, interpolation), `curve-validation` (interpolation), `acoustic-probe3d` (window), `gjk-epa3d` (winding), `swing-twist3d` (substring of "swing"), `pbf-fluid3d` (drag, wind).
- **Search 2** (sources): `rg -l -i "bisection|bisect|brent|newton.?raphson|secant|lerp|interpolat|drag|viscosity|reynolds" .cartograph/library --glob '*.nim'`. Hits were fluid, quaternion slerp, EM, thin-shell CCD, bench-stats and curve-validation files. None is an aerodynamics or scalar root-finding library.
- **Candidates inspected:**
  - `universal-curve-validation-nim` v1.0.0 — **reuse in tests**. Verified signatures: `initReferenceCurve*[T: SomeFloat](pts: openArray[DataPoint[T]]): ReferenceCurve[T]`, `evalCurve*[T: SomeFloat](curve: ReferenceCurve[T]; x: T): T`, `validateAgainstCurve*[T: SomeFloat](samples: openArray[DataPoint[T]]; curve: ReferenceCurve[T]; minRelTol = -0.05; maxRelTol = 0.05; relDenomFloor = 1e-6): CurveErrorMetrics[T]`, `estimateConvergenceOrder*[T: SomeFloat](stepSizes, errors: openArray[T]): ConvergenceFit[T]`. Already live-imported through `src/nim_physics/validation.nim`. `initReferenceCurve` allocates, so it is used only in tests, never in `step()`.
  - `universal-rheology3d-nim` — interpolation is internal to viscosity/thermal models; not reusable.
  - `universal-fp-state-hash-nim` — already used by `worldStateHash`; reuse indirectly for aero hashing through `StateHasher`.
  - Fluid widgets — particle drag, not lifting-surface aerodynamics.
- **No aerodynamics, rotor, inflow, atmosphere or scalar root-finding widget exists.**

### Slot 3 extraction plan
- **Slug:** `universal-aerodynamics3d-nim`, version `1.0.0`, domain `universal`, language Nim, zero dependencies.
- **Layout:** `widget.json`, `aerodynamics3d.nimble`, `config.nims`, `src/aerodynamics3d_lib.nim`, `tests/test_aerodynamics3d.nim`, `examples/example_usage.nim` (ISA table, polar sweep, hover rotor), following `universal_electromagnetics3d_nim`.
- **API:** §5.1.
- **Validation:** `cartograph validate && cartograph checkin` in the widget directory, then install into `cg/universal_aerodynamics3d_nim`. Do not edit `.cartograph/library/` by hand and do not change any production deployment, release or merge.
- **Wiring:** `src/nim_physics/fields/aerodynamics.nim` imports the installed widget; no shadow copy of the kernels in `src/`. `cg/` is already in `installDirs`.
- **Ledger:** Gate 4 in `tests/test_slice39_packaging_and_dedup.nim` goes from `42 total / 33 live` to `43 total / 34 live` (33 active `src/` + 1 bench), 9 deferred unchanged.

---

## 7. Verification Plan for Slot 3 — `tests/test_slice48_aerodynamics.nim`

Every gate runs for `float64` and `float32`. Tolerances: analytic comparisons `1e-12` (`f64`) / `1e-5` (`f32`) unless stated.

1. **S48-1 Atmosphere & polar:** ISA $\rho(0)=1.225$, $\rho(11\,\text{km})=0.363918$; polar $C^0$ across $\pm\alpha_s$; $C_D(90^\circ) = 1.11 + 0.018\,AR$; reversed-flow mirror; strip drag equals polar drag when $\sigma = 1$ at $\alpha \in \{16^\circ, 30^\circ, 60^\circ, 90^\circ\}$ (regression for §3 item 1).
2. **S48-2 Wagner:** step response vs $1 - 0.165e^{-0.0455s} - 0.335e^{-0.3s}$; steady init stays steady; large $\Delta s$ stays bounded.
3. **S48-3 Sphere:** Morrison $C_D$ finite for $Re \in [10^{-4}, 10^9]$ in `f32`; Stokes limit $24/Re$; Magnus antisymmetry under spin reversal.
4. **S48-4 Disk inflow:** hover $=1$; axial climb and windmill branches vs closed form; VRS grid has no NaN and no negative inflow; steepest axial transition at $\bar v_z \approx -2$ recorded; symmetry in $\bar v_x$.
5. **S48-5 Rotor:** hover `T=54.4447 N` (`f64`, regression); bisection eval count bounded (`<= 64` `f64`, `<= 36` `f32`) over the 1188-case sweep; $\Omega \to 0$ fallback finite; $T/\rho$ constant across density; $Y$ and $M_{roll}$ antisymmetric under spin reversal; Cheeseman–Bennett $= 4/3$ at $z = R/2$; azimuth convergence $N_\psi = 36/72/144$.
6. **S48-6 Lifting surface:** strip roll damping $C_{l_p}$ vs $-C_{L,\alpha}/6$ (rectangular wing) and vs the strip-integrated linear reference (rel `< 2%`, prototype `1.775e-2`); zero airspeed gives zero force.
7. **S48-7 Phugoid:** (a) constant-$\alpha$ Lanchester gate `relErr < 1%`; (b) free 6-DoF regression `7.9917 s` within `2%`, attached $\alpha$, finite; (c) `tailInc = 0` departure finite.
8. **S48-8 End-to-end `PhysicsWorld[T].step()`:** quadrotor hover, ground-effect liftoff, yaw imbalance, Magnus ball, terminal velocity vs bisection reference (prototype `relErr <= 2.54e-3`); compare external pre-step forcing against internal per-substep impulses for substeps `1, 4, 8` and confirm the impulse path does not scale with substep count.
9. **S48-9 Adversarial sweeps:** speeds, advance ratio $\mu \in [0, 1]$, $\alpha \in [-180^\circ, 180^\circ]$, pitch, mass/inertia ratios, $\rho \in [0.3, 2]$, VRS descent rates $V_z/v_h \in [-8, 0]$, near-zero velocity and $\Omega \to 0$, aspect ratios $\in [1, 50]$, both precisions; all outputs finite.
10. **S48-10 Determinism, allocation, packaging:** `S == T1 == T4 == T8` across `soCanonical/soColoredScalar/soColoredSimd` with aero active; `stepParallel` equals `step` bit-exactly; ARC == ORC; zero steady-state allocations under `-d:nimAllocStats`; existing hashes unchanged when aero is inactive; Gate 4 `43/34`.

External comparisons are limited to closed-form or standard values already reproduced in Notes 189–190 (ISA tables, Jones coefficients, Prandtl relations, Lanchester, Cheeseman–Bennett, Glauert branches, Morrison/Stokes). No digitized NACA polar or flight-test curve is claimed unless Slot 3 obtains and cites the actual source data; if such data is used, compare it with `validateAgainstCurve` from `universal-curve-validation-nim`.

**Packaging and examples:** `examples/flight_dynamics.nim` (glider phugoid + quadrotor + Magnus ball). `benchmarks/bench_suite.nim` gains one mixed aero scene row, which must show `0.00` allocs/step. Run `nimble test`, `nimble examples`, `nimble bench_allocs`, `nimble verify_pkg`.

---

## 8. Next Step

Cycle 191 (Slot 3 — Build Slice 48): implement §5, apply the fixes in §2–§3, run §7, update the vault, and commit locally without pushing.
