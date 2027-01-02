# 368 — DF-1 spec frozen (Cycle 358, Slot 2): F-16 6-DOF flight core

**Cycle 358 (Slot 2), Jan 1, 2027.** Research/spec freeze only; no engine code changed. Cycle 359 builds this as DF-1 (Slice 90 on the continuous slice counter). This note supersedes the draft APIs in notes 366 and 367 wherever they differ. Source line numbers refer to commit `ab4185c`.

Labels: **[V]** checked against repository source or the cited data this cycle; **[C]** computed this cycle by scratch code in `/workspace/df1-cycle358/`; **[P]** frozen design choice or tolerance; **[U]** unverified. Source IDs S1–S8 are those of note 366.

## 1. Frozen scope

In DF-1:
1. ISA 1976 geometric and geopotential atmosphere, plus legacy F-16 atmosphere for validation.
2. Original Nim implementation of the reduced F-16 aerodynamic and engine model, embedded numerical tables, and constant uniform wind.
3. One dynamic compound rigid body per aircraft in `PhysicsWorld`, with an explicit inertia override; serial, parallel-team, and island-parallel fallback behavior.
4. Energy ledger, hashing, fault latching, lifecycle, and explicit refusal of unsupported snapshots.
5. Offline level and steady-turn trim, longitudinal linearization, a minimal 60 Hz autopilot, and time-based command schedules.
6. Attribution file, tests, and the 180 s viability scene.

Deferred to **DF-1b**, in priority order:
1. Minimal `flight_take.json` export and its event stream. The note 365 addendum allows this "in DF-1 (or right after it)"; DF-1 writes diagnostic CSV only.
2. `FLGT` snapshot chunk (next free bit 23, rank 32), exact continuation, and rollback steps for worlds containing aircraft.
3. Fuel burn and runtime changes of mass or inertia.
4. Climbing-turn trim (Garza & Morelli pp. 13–14) and other non-level trims.
5. Legacy elevator extrapolation over 24°–25°, and 3-D tables.
6. `FlightWorld` convenience facade. DF-1 users call `PhysicsWorld` directly.
7. Distribution of flight evaluation across worker threads. In DF-1 the team kernel runs flight on thread 0.

Post-stall/high-α data, thrust vectoring, turbulence, and terrain remain DF-2 and later. Do not modify nim_animation or Scene Director work.

## 2. OQ-DF-15 final licensing decision

**Decision: proceed with the reduced F-16 model under the following conditions.** Write original Nim equations and embed only numerical values in our own layout. Do not copy Fortran, MATLAB, DAVE-ML XML, scripts, or source comments into the repository. Do not vendor third-party source files, GPL ports, or JSBSim XML.

Honest status:
- NASA TP-1538 mass, inertia, geometry, and limits come from a US government work and may be used in the US with attribution.
- The reduced tables match between the Caltech Fortran file and NASA DAVE-ML. Both SHA-256 values were rechecked this cycle and match note 366: Caltech `06f744f56d132d01230677ea5418be1e9156f80fb69e8cca5ab87aca19b0bbed`; DAVE-ML `6da3fad6192ebf2bd16170c379890df5db03e67a00e9bbdd1b58646803491e73`. Neither states an explicit license. DAVE-ML embeds "Copyright (C) 2000 Eugene A. Morelli".
- This is an engineering risk decision, not a license grant and not legal advice. The reduced selection of tables may itself be protected as a compilation; that residual risk remains. Treatment outside the US was not researched [U].
- The repository's MIT license covers the original Nim code. Mark the embedded third-party numerical data as not originally MIT-authored, and do not claim to relicense it.
- If a rights holder objects, or if Ben requires completely unencumbered data, replace `f16_data.nim` with data digitized directly from NASA TP-1538 and revalidate the trim gates. Do not expect that replacement to reproduce the reduced-model trim values exactly.

**Attribution file:** `src/nim_physics/flight/THIRD_PARTY_F16.md`, inside the installed `nim_physics` directory (precedent: `src/nim_physics/detlibm/LICENSE.openlibm.md`). The build checks that the package installation includes it; if it does not, add it to the package installation explicitly. Link to it from the README in one sentence. Contents outline:
1. Title and statement identifying which files contain third-party numerical data (`f16_data.nim` and `tests/fixtures/f16_dave_check_cases.csv`), and that those values are separate from the MIT-licensed original Nim code.
2. Table of sources with title, authors, URL, revision, SHA-256, and what was taken from each: NASA TP-1538 (Nguyen et al., 1979); NASA/TM-2003-212145 (Garza & Morelli, 2003); Stevens & Lewis, *Aircraft Control and Simulation*; Caltech/Richard Murray F-16 model; Morelli's MATLAB model and its copyright notice; NASA Bruce Jackson DAVE-ML Mod K; US Standard Atmosphere 1976.
3. License/provenance status of each source, stating plainly where no explicit license was found.
4. Statement that the equations were rewritten independently and that no endorsement by NASA, Caltech, or the authors is implied.
5. Removal/replacement procedure if a rights holder objects.

Populate `DataProvenance.license` with either `"US government work (17 U.S.C. §105)"` or `"No explicit license found; see THIRD_PARTY_F16.md"`.

## 3. Files

New:
| File | Contents |
|---|---|
| `src/nim_physics/flight/flight_types.nim` | Common errors, flags, frames-independent enums, commands, provenance |
| `src/nim_physics/flight/aero_tables.nim` | Generic 1-D/2-D nonuniform interpolation |
| `src/nim_physics/flight/atmosphere.nim` | Flight atmosphere wrapper |
| `src/nim_physics/flight/f16_data.nim` | Canonical float64 constants and aircraft loader |
| `src/nim_physics/flight/aircraft.nim` | Aircraft data types, validation, frame conversion, coefficients, engine, wrench |
| `src/nim_physics/flight/trim.nim` | Trim, initialization, linearization, eigenvalues |
| `src/nim_physics/flight/controller.nim` | Autopilot and actuator/engine integration state |
| `src/nim_physics/flight/flight_state.nim` | `FlightSystem`, aircraft records, ledger, hashing |
| `src/nim_physics/flight/THIRD_PARTY_F16.md` | Attribution |
| `src/nim_physics/dynamics/world_flight.nim` | Included by `world.nim` after `./world_flex`; world API and hooks |
| `tests/fixtures/f16_dave_check_cases.csv` | 17 numerical check cases from G4 |
| `tests/test_df1_model.nim` | G1–G7 |
| `tests/test_df1_world.nim` | G8–G16 |
| `tests/test_df1_scene.nim` | G17, imports the shared scene |
| `tests/df1_scene.nim` | Shared scene implementation, not itself a test entry point |
| `examples/f16_flight_180s.nim` | Runs the same scene via `import ../tests/df1_scene` and writes CSV |
| `tests/test_df1_model.nims`, `tests/test_df1_world.nims`, `tests/test_df1_scene.nims` | Same settings as existing Slice 89 tests: `opt=speed`, `mm=arc`, `define=nimAllocStats` |

Modified: `src/nim_physics/dynamics/world.nim`, `src/nim_physics/collision/compound.nim`, `src/nim_physics/dynamics/world_numerical.nim`, `src/nim_physics/numerical_validation.nim`, `src/nim_physics/dynamics/snapshot.nim`, `src/nim_physics.nim`, `README.md`, `tests/time_budget.tsv`, and vault files.

Dependency order: `flight_types` → `aero_tables`, `atmosphere`, `aircraft` → `f16_data`, `trim`, `controller` → `flight_state`. Aircraft types are declared in `aircraft.nim`; `f16_data.nim` imports `aircraft.nim`. None of the flight modules imports `dynamics/world`. World imports `flight_state` and exports the public flight modules; `src/nim_physics.nim` additionally imports and exports them. Because `aircraft.nim` and `trim.nim` need conversion of a full aircraft set to float64, put `toFloat64Aircraft` in `aircraft.nim`.

## 4. Conventions and model

Public units are SI, radians, and seconds. Only `float32` and `float64` are supported; put `static: doAssert T is (float32 or float64)` in loaders and world creation.

- Conversions: 1 ft = 0.3048 m; 1 lb = 0.45359237 kg; 1 lbf = 0.45359237 × 9.80665 N; 1 slug = 1 lbf·s²/ft; 1 slug·ft² = 1.3558179483314 kg·m²; 1 slug/ft³ = 515.3788183932 kg/m³.
- Mass and geometry: note 366 §3.1. Use mass 20,500 × 0.45359237 kg and exact conversions of the published US inertia values. Engine momentum: 160 slug·ft²/s = 216.930871733 kg·m²/s along aerospace +x.
- World: +X north, +Y up, +Z east. Altitude is world Y (Y = 0 is sea level).
- Aerospace axes: x forward, y right, z down. Engine-local aerodynamic axes: x forward, y up, z right. `C(x,y,z) = (x, −z, y)`; `C⁻¹(X,Y,Z) = (X, Z, −Y)`.
- Orientation from heading ψ (positive toward east), pitch θ (nose up), bank φ (right wing down):
  `q = quatFromAxisAngle(Y, −ψ) * quatFromAxisAngle(Z, θ) * quatFromAxisAngle(X, φ)`.
  Recover with world forward `F`, up `U`, right `R` of the aerodynamic frame: `θ = asin(clamp(F.y,−1,1))`, `ψ = atan2(F.z,F.x)`, `φ = atan2(−R.y,U.y)`.
- Aerodynamic equations are exactly those in note 366 §3.3. Convert angles with π, including the CZ sideslip term. CG correction remains the aerodynamic moment correction; changing `xcg` does not move the collider.
- Tables are stored in their source units: aerodynamic axes in degrees; engine axes in feet and Mach. Engine altitude uses world altitude converted to feet, with no geopotential conversion. Engine values are stored in newtons after conversion in float64.

### 4.1 Boundaries (resolves OQ-DF-16)

- Default `bpClampFlag`: clamp finite out-of-range table inputs to the nearest boundary and set the corresponding flag. No silent extrapolation.
- `bpStrict`: pure functions return the clamped value plus flags; the world records a fault before applying flight impulses. Exact endpoints are valid.
- In `bpStrict`, `setControls`, `setFlightSchedule`, and `addAircraft` reject finite out-of-range commands with `FlightError`. In `bpClampFlag`, world commands clamp finite throttle to [0,1], elevator to ±25°, aileron to ±21.5°, rudder to ±30°, and flag clamping. Actuator state obeys the same limits.
- The pure coefficient function clamps α to [−10°,45°], β to ±30°, and the elevator used by CX and Cm to ±24°. The same clamped β is used in CY and CZ. CZ's linear elevator term uses the elevator clamped to ±25°. Aileron and rudder remain unclamped in the **pure** coefficient function and only raise flags beyond physical limits, because DAVE-ML cases 12 and 13 use ±24.1°. World evaluation always passes already limited surfaces.
- Engine altitude and Mach are clamped to [0,50,000] ft and [0,1], with `ffEngineAltitude` and `ffMach`.

### 4.2 Air data and low speed

- Air-relative world velocity = `v − wind`, converted to aerospace as `(u,v,w)`.
- If airspeed is exactly zero: α = β = 0, aerodynamic force and moment are zero, flag low speed. Thrust and engine-momentum torque still apply.
- Otherwise `α = atan2(w,u)`, `β = atan2(v, hypot(u,w))`.
- For airspeed ≥ 5 m/s, damping is as published. For 0 < airspeed < 5 m/s, divide damping rate terms by 5 m/s and multiply them by `s²(3−2s)`, `s = airspeed/5`, and flag low speed. Apply the CG correction after adding damping, as in the published order.
- Load factors at the CG: with non-gravitational aerospace force `F`, `(nx,ny,nz) = (F.x, F.y, −F.z)/(m |g|)`. If gravity is zero, report zero.

### 4.3 Atmosphere

- `amIsa1976Geometric` (default): `H = r0 Z/(r0+Z)`, `r0 = 6,356,766 m`, then `evalIsa1976[T](H)`. Reject non-finite altitude; if `Z ≤ −r0/2`, raise `FlightError` (world: fault).
- `amIsa1976Geopotential`: pass altitude directly to `evalIsa1976`.
- ISA altitudes outside [−1000,20000] m in H are clamped by the wrapper and flag `ffAtmosphere`.
- `amLegacyF16`: clamp altitude to [−1000,20000] m with the same flag; convert to feet.
  `f = 1 − 0.703×10⁻⁵ h_ft`; temperature 519 f °R below 35,000 ft, otherwise 390 °R; density `0.002377 f^4.14` slug/ft³; sound speed `sqrt(1.4 × 1716.3 × T_R)` ft/s. Convert to SI. Legacy pressure is derived as `ρ × 287.05287 × T_K`; viscosity uses `sutherlandViscosity`.
- Mach = airspeed / sound speed; dynamic pressure = ½ ρ airspeed².

### 4.4 Engine and actuators

Use note 366 §3.3 for throttle-to-power and power-rate branches, as rechecked against Caltech [V]. Below military, the difference ΔP is **signed** (target minus actual), matching Caltech `RTAU`: ΔP ≤ 25 gives 1 s⁻¹.
- Correct thrust: `P < 50`: `T_idle + (T_mil−T_idle) P/50`; otherwise `T_mil + (T_max−T_mil)(P−50)/50`.
- Each substep evaluates thrust from current power, then advances power with `P ← target + (P−target) exp(−rate h)`, choosing the branch at the start of the substep, and clamps to [0,100].
- Throttle inversion from power: if `P ≤ 64.94×0.77`, `θ = P/64.94`; else `θ = (P+117.38)/217.38`. Preserve the published small discontinuity at 0.77 (50.0038 versus just above it 50.0026).
- **New finding [C]:** the engine table is not monotonic everywhere. At 50,000 ft, idle thrust exceeds military thrust at Mach 0 (1,860 vs 1,400 lbf) and Mach 0.2 (1,700 vs 1,400 lbf). Do not reject or alter these data.
- Thrust inversion: examine segments [0,50] and [50,100] in that order. Collect roots where the segment brackets the required thrust; a flat segment equal to the target contributes its starting power. Choose the lowest power. If no root exists, report failure; the controller then uses the knot among 0, 50, 100 whose thrust is closest to the requirement (tie: lower power).
- Actuators, each substep after applying loads: `lag = δ + (δ_cmd−δ)(1−exp(−h/0.0495))`, then `gimbalStep(δ, lag, rate, limit, h)`. Rates: elevator 60°/s, aileron 80°/s, rudder 120°/s [P]. Commands are limited as above; the autopilot limits elevator to ±24°.
- `fcmDirectBypassActuators` sets surfaces immediately to the command at the beginning of the substep, before loads. Engine power still follows engine dynamics in every mode.

## 5. Exact public API and data layout

All generic floating-point parameters below are `T: SomeFloat`. Use the existing engine types `Vec3[T]`, `Mat3[T]`, and `Quat[T]`.

```nim
# flight/flight_types.nim
type
  FlightError* = object of ValueError
  BoundaryPolicy* = enum bpClampFlag, bpStrict
  FlightFlag* = enum
    ffAlpha, ffBeta, ffElevator, ffAileron, ffRudder, ffThrottle,
    ffAtmosphere, ffEngineAltitude, ffMach, ffLowSpeed, ffAttitude,
    ffControlSaturated, ffContact
  FlightFlags* = set[FlightFlag]
  ProvenanceKind* = enum pkPublished, pkReduced, pkDerived, pkProposed
  DataProvenance* = object
    source*, revision*, sha256*, license*, attribution*: string
    kind*: ProvenanceKind
  FlightControlMode* = enum fcmDirect, fcmDirectBypassActuators, fcmAutopilot
  FlightLoadMode* = enum flmFull, flmRigidOnly   ## flmRigidOnly: zero aero, thrust and engine torque
  FlightCommand*[T: SomeFloat] = object
    throttle*: T                    ## 0..1
    elevator*, aileron*, rudder*: T ## rad

# flight/aero_tables.nim
type
  TableStatus* = enum tsOk, tsClamped, tsOutOfRange
  FlightTable*[T: SomeFloat] = object
    x*, y*: seq[T]                  ## y empty for 1-D
    values*: seq[T]                 ## 2-D: values[i*y.len + j]
  TableValue*[T: SomeFloat] = object
    value*: T
    status*: TableStatus

func initFlightTable1*[T: SomeFloat](x, values: openArray[T]): FlightTable[T]
func initFlightTable2*[T: SomeFloat](x, y, values: openArray[T]): FlightTable[T]
func lookupTable*[T: SomeFloat](t: FlightTable[T]; x: T;
  policy: BoundaryPolicy = bpClampFlag): TableValue[T]
func lookupTable*[T: SomeFloat](t: FlightTable[T]; x, y: T;
  policy: BoundaryPolicy = bpClampFlag): TableValue[T]

# flight/atmosphere.nim
type
  AtmosphereMode* = enum amIsa1976Geometric, amIsa1976Geopotential, amLegacyF16
  AtmosphereConfig*[T: SomeFloat] = object
    mode*: AtmosphereMode           ## keeps the documented generic API; no scalar stored in DF-1
  FlightAir*[T: SomeFloat] = object
    isa*: IsaState[T]
    mach*, dynamicPressure*: T
    flags*: FlightFlags

func flightAir*[T: SomeFloat](cfg: AtmosphereConfig[T]; altitudeM, airspeed: T): FlightAir[T]

# flight/aircraft.nim
type
  ControlLimits*[T: SomeFloat] = object
    elevator*, aileron*, rudder*: T          ## positive symmetric limits, rad
    elevatorRate*, aileronRate*, rudderRate*: T
    timeConstant*: T
  DampingIndex* = enum diCXq, diCYr, diCYp, diCZq, diClr, diClp, diCmq, diCnr, diCnp
  AeroTables*[T: SomeFloat] = object
    cx*, cm*, cz*, cl*, cn*: FlightTable[T]
    dlda*, dldr*, dnda*, dndr*: FlightTable[T]
    damping*: array[DampingIndex, FlightTable[T]]
  EngineTables*[T: SomeFloat] = object
    idle*, military*, maximum*: FlightTable[T]
  AircraftSet*[T: SomeFloat] = object
    name*: string
    revision*: string
    mass*, wingArea*, span*, chord*, xcg*, xcgRef*: T
    inertiaBody*: Mat3[T]            ## about CG, aerospace axes
    engineMomentum*: T
    limits*: ControlLimits[T]
    tables*: AeroTables[T]
    engine*: EngineTables[T]
    provenance*: seq[DataProvenance]
  AeroInput*[T: SomeFloat] = object
    airspeed*, alpha*, beta*: T
    rates*: Vec3[T]                  ## aerospace p, q, r, rad/s
    elevator*, aileron*, rudder*: T  ## actual surface deflections, rad
  AeroCoefficients*[T: SomeFloat] = object
    cx*, cy*, cz*, cl*, cm*, cn*: T
    flags*: FlightFlags
  FlightWrench*[T: SomeFloat] = object
    aeroForce*, thrustForce*, aeroMoment*, engineMoment*: Vec3[T] ## aerospace
    coefficients*: AeroCoefficients[T]
    air*: FlightAir[T]
    thrust*: T
    flags*: FlightFlags
  ThrottleSolution*[T: SomeFloat] = object
    feasible*: bool
    power*, throttle*: T

func aerospaceToEngine*[T: SomeFloat](v: Vec3[T]): Vec3[T]
func engineToAerospace*[T: SomeFloat](v: Vec3[T]): Vec3[T]
func flightOrientation*[T: SomeFloat](heading, pitch, bank: T): Quat[T]
func flightEuler*[T: SomeFloat](q: Quat[T]): tuple[heading, pitch, bank: T]
proc validateAircraftSet*[T: SomeFloat](s: AircraftSet[T])
func toFloat64Aircraft*[T: SomeFloat](s: AircraftSet[T]): AircraftSet[float64]
func aeroCoefficients*[T: SomeFloat](s: AircraftSet[T]; input: AeroInput[T];
  policy: BoundaryPolicy = bpClampFlag): AeroCoefficients[T]
func throttlePower*[T: SomeFloat](throttle: T): T
func engineThrust*[T: SomeFloat](s: AircraftSet[T]; power, altitudeM, mach: T;
  policy: BoundaryPolicy = bpClampFlag): tuple[thrust: T, flags: FlightFlags]
func enginePowerStep*[T: SomeFloat](power, throttle, h: T): T
func inverseThrust*[T: SomeFloat](s: AircraftSet[T]; required, altitudeM, mach: T): ThrottleSolution[T]
func aircraftWrench*[T: SomeFloat](s: AircraftSet[T]; airVelocityBody, rates: Vec3[T];
  altitudeM, power: T; surfaces: FlightCommand[T]; atm: AtmosphereConfig[T];
  policy: BoundaryPolicy = bpClampFlag): FlightWrench[T]

# flight/f16_data.nim
proc loadAircraftSet*[T: SomeFloat](name: string): AircraftSet[T]
proc scaledAircraft*[T: SomeFloat](s: AircraftSet[T]; massRatio: T): AircraftSet[T]
```

Table rules: each axis has at least two finite, strictly increasing values after casting to T; values are finite and the length matches. Invalid construction raises `FlightError`. Lookup uses binary search. At an exact node, return that stored node value; when only one coordinate of a 2-D lookup is exact, interpolate along the other. Use `(1−u)a + u b`. Out-of-range status is `tsClamped` or `tsOutOfRange` according to policy, and the returned value is clamped in both cases. Non-finite lookup input, or calling the wrong-dimensional overload, raises `FlightError`.

`loadAircraftSet` accepts only `"f16-reduced"`; any other name raises `FlightError`. It returns the NASA default `xcg = 0.35`. Validation tests and the viability scene set `s.xcg = T(0.30)`. Canonical data are float64 constants; cast once to T. `scaledAircraft` requires a finite positive ratio and multiplies mass and inertia by that ratio.

`validateAircraftSet` requires finite values, positive mass and geometry, `0 ≤ xcg ≤ 1`, positive limits and time constant, a symmetric inertia tensor within `64 × epsilon(T)` relative to its largest absolute element, principal moments > 0, and the triangle inequalities between principal moments within the same tolerance. DF-1 requires the same table axes as the built-in F-16 (cast to T), so the autopilot can rely on them; table values may differ. Validate every table. Engine inversion does not require monotonic engine data.

Cached wrench: `surfaces.throttle` is ignored by `aircraftWrench`; power determines thrust. Engine moment is `−ω × (engineMomentum, 0, 0)`. Do not add rigid-body gyroscopic torque.

```nim
# flight/trim.nim
type
  TurnDirection* = enum tdRight, tdLeft
  TrimStatus* = enum trsOk, trsInfeasible, trsNoConvergence
  TrimReason* = enum trnNone, trnThrustBelowIdle, trnThrustAboveAvailable, trnNoRoot
  TrimResult*[T: SomeFloat] = object
    status*: TrimStatus
    reason*: TrimReason
    airspeed*, altitudeM*, alpha*, beta*, pitch*, bank*, turnRate*: T
    rates*: Vec3[T]
    controls*: FlightCommand[T]
    power*, requiredThrust*: T
    residual*: T
    iterations*: int
  AircraftInit*[T: SomeFloat] = object
    position*: Vec3[T]               ## CG, world
    orientation*: Quat[T]            ## aerodynamic frame -> world
    velocity*: Vec3[T]               ## world ground velocity
    rates*: Vec3[T]                  ## aerospace p, q, r
    power*: T                        ## percent, 0..100
    surfaces*: FlightCommand[T]      ## initial actual deflections
    command*: FlightCommand[T]
    mode*: FlightControlMode
    loadMode*: FlightLoadMode
  LongitudinalLinearization* = object
    a*: array[4, array[4, float64]]  ## [V (m/s), alpha, theta, q]
  FlightEigenvalue* = object
    re*, im*: float64

proc trimLevel*[T: SomeFloat](s: AircraftSet[T]; airspeed, altitudeM: T;
  atm: AtmosphereConfig[T]; gravity: T): TrimResult[T]
proc trimTurn*[T: SomeFloat](s: AircraftSet[T]; airspeed, altitudeM, loadFactor: T;
  direction: TurnDirection; atm: AtmosphereConfig[T]; gravity: T): TrimResult[T]
proc initFromTrim*[T: SomeFloat](s: AircraftSet[T]; tr: TrimResult[T];
  position: Vec3[T]; heading: T; wind: Vec3[T]): AircraftInit[T]
proc linearizeLongitudinal*[T: SomeFloat](s: AircraftSet[T]; tr: TrimResult[T];
  atm: AtmosphereConfig[T]; gravity: T): LongitudinalLinearization
proc longitudinalEigenvalues*[T: SomeFloat](s: AircraftSet[T]; tr: TrimResult[T];
  atm: AtmosphereConfig[T]; gravity: T): seq[FlightEigenvalue]
```

Gravity arguments are positive magnitudes in m/s². Invalid trim inputs raise `FlightError`; valid but unsolved cases return a status. `trimTurn` with load factor 1 delegates to level trim.

```nim
# flight/controller.nim and flight/flight_state.nim
type
  AutopilotCommand*[T: SomeFloat] = object
    altitudeM*, airspeed*, bank*: T
    useAlpha*: bool
    alpha*: T

  FlightScheduleEntry*[T: SomeFloat] = object
    timeS*: float64
    mode*: FlightControlMode
    controls*: FlightCommand[T]
    autopilot*: AutopilotCommand[T]
  FlightSchedule*[T: SomeFloat] = seq[FlightScheduleEntry[T]]

  ControllerState*[T: SomeFloat] = object
    alphaIntegral*, speedIntegral*, verticalSpeedCmd*: T
    held*: FlightCommand[T]
    nextTick*: int64
    lastUpdateS*: float64
    forceUpdate*: bool
    started*: bool
    updates*: uint64

  AircraftId* = object
    body*: BodyHandle
    slot*, generation*: uint32

  FlightEnvironment*[T: SomeFloat] = object
    atmosphere*: AtmosphereConfig[T]
    wind*: Vec3[T]                   ## constant, world frame
    boundary*: BoundaryPolicy

  FlightWork* = enum fwThrust, fwAero, fwAeroMoment, fwEngineMoment
  DiscreteWork* = enum
    dwThrust, dwAero, dwAeroMoment, dwEngineMoment,
    dwGravity, dwPotential, dwExternal, dwBaseRemainder,
    dwOther, dwExternalEdit

  FlightEnergyLedger* = object
    initialEnergyJ*: float64
    physical*: array[FlightWork, float64]
    discrete*: array[DiscreteWork, float64]
    physicalAbsJ*, discreteAbsJ*: float64

  FlightClosure* = object
    deltaEnergyJ*: float64
    discreteResidualJ*, physicalResidualJ*: float64
    discreteRelative*, physicalRelative*: float64

  FlightCheckpoint*[T: SomeFloat] = object
    pos*, linVel*, angVel*: Vec3[T]
    rot*: Quat[T]

  AircraftRecord*[T: SomeFloat] = object
    active*: bool
    generation*: uint32
    body*: BodyHandle
    principalRot*: Quat[T]           ## q_AP
    principalInertia*: Vec3[T]
    installedInvMass*: T
    installedInvInertia*: Vec3[T]
    power*: T
    surfaces*, direct*: FlightCommand[T]
    mode*: FlightControlMode
    loadMode*: FlightLoadMode
    autopilot*: AutopilotCommand[T]
    controller*: ControllerState[T]
    schedule*: FlightSchedule[T]
    scheduleCursor*: int
    flags*, stickyFlags*, commandFlags*: FlightFlags
    wrench*: FlightWrench[T]
    ledger*: FlightEnergyLedger
    checkpoint*: FlightCheckpoint[T] ## last closed state, including external-edit detection

  FlightKernel* = enum fkSerial, fkTeam
  FlightSystem*[T: SomeFloat] = object
    env*: FlightEnvironment[T]
    timeS*: float64
    substeps*: uint64
    liveCount*: int
    slots*: seq[AircraftRecord[T]]
    sets*: seq[AircraftSet[T]]       ## parallel to slots; copied at creation
    digests*: seq[uint64]            ## parallel to slots
    fault*: NumericalDiagnostic
    kernelSubsteps*: array[FlightKernel, uint64] ## diagnostic only
```

```nim
# dynamics/world_flight.nim
proc setFlightEnvironment*[T: SomeFloat](w: var PhysicsWorld[T]; env: FlightEnvironment[T])
func flightEnvironment*[T: SomeFloat](w: PhysicsWorld[T]): FlightEnvironment[T]
func flightTime*[T: SomeFloat](w: PhysicsWorld[T]): float64
proc addAircraft*[T: SomeFloat](w: var PhysicsWorld[T]; s: AircraftSet[T];
  init: AircraftInit[T]): AircraftId
proc removeAircraft*[T: SomeFloat](w: var PhysicsWorld[T]; id: AircraftId)
proc setControls*[T: SomeFloat](w: var PhysicsWorld[T]; id: AircraftId;
  cmd: FlightCommand[T]; bypassActuators: bool = false)
proc setAutopilot*[T: SomeFloat](w: var PhysicsWorld[T]; id: AircraftId;
  cmd: AutopilotCommand[T])
proc setFlightSchedule*[T: SomeFloat](w: var PhysicsWorld[T]; id: AircraftId;
  schedule: FlightSchedule[T])

type AircraftState*[T: SomeFloat] = object
  body*: BodyHandle
  position*, velocity*: Vec3[T]
  orientation*: Quat[T]              ## aerodynamic; export order x,y,z,w
  rates*: Vec3[T]                    ## aerospace
  heading*, pitch*, bank*: T
  airspeed*, alpha*, beta*, mach*, altitudeM*: T
  loadFactors*: Vec3[T]              ## nx, ny, nz
  surfaces*, controls*: FlightCommand[T]
  power*, thrust*, mass*: T
  mode*: FlightControlMode
  controllerUpdates*: uint64
  controllerIntegrals*: tuple[alpha, speed: T]
  flags*, stickyFlags*: FlightFlags

func aircraftState*[T: SomeFloat](w: PhysicsWorld[T]; id: AircraftId): AircraftState[T]
func flightEnergyLedger*[T: SomeFloat](w: PhysicsWorld[T]; id: AircraftId): FlightEnergyLedger
func flightEnergyClosure*[T: SomeFloat](w: PhysicsWorld[T]; id: AircraftId): FlightClosure
func flightKernelSubsteps*[T: SomeFloat](w: PhysicsWorld[T]; kernel: FlightKernel): uint64
proc clearAircraftStickyFlags*[T: SomeFloat](w: var PhysicsWorld[T]; id: AircraftId)
```

Add private field `flight: FlightSystem[T]` to `PhysicsWorld[T]`. `FlightSystem` data are value types; there are no references or closures, so copying a world copies flight state.

Lifecycle and API semantics:
- `addAircraft` validates everything before creating the body, then copies the aircraft set. It normalizes a finite initial quaternion only if its norm differs from 1 by at most 1e-4; otherwise reject. Reject negative or non-finite power, power > 100, and non-finite inputs. Reuse the lowest-index inactive slot, preserving its incremented generation; first generation is 1.
- `removeAircraft` detaches flight behavior and leaves the rigid body unchanged. Destroying the body also deactivates the record. Each deactivation increments the slot generation, clears that slot's schedule to empty, and decrements `liveCount`. Keep tombstones, clock, and environment even after the last aircraft is removed.
- Stale IDs raise `FlightError` and change nothing.
- `setControls` and `setAutopilot` do not remove an installed schedule; a later schedule entry can override them. An empty schedule clears it.
- Schedules are in absolute flight time. Times must be finite, ≥ 0, and strictly increasing. Installing a schedule sets the cursor to the first entry whose time is ≥ current flight time minus tolerance. Apply all due entries in order.
- When entering autopilot, reset integrals and vertical-speed command to zero and force an immediate controller update on the next substep. Updating an already active autopilot command only replaces the command; the controller consumes it at its next tick.
- `aircraftState` derives pose, velocity, airspeed, and angles from the current committed body state. Load factors, thrust, and flags are from the last flight evaluation; before the first step they are evaluated from the initial state without mutation.
- `AircraftInit` default zero orientation is invalid; construct it with `initFromTrim` or set `identityQuat`.

## 6. Inertia override

Add to `src/nim_physics/collision/compound.nim`:
```nim
func principalAircraftFrame*[T: SomeFloat](inertia: Mat3[T]): tuple[principal: Vec3[T], rot: Quat[T]]
func buildCompoundShapeWithMass*[T: SomeFloat](inputs: openArray[CompoundChildInput[T]];
  mass: T; inertiaAtOrigin: Mat3[T]): CompoundBuildResult[T]
```
`inertiaAtOrigin` is expressed in the engine-local authoring frame, about the origin. Convert the aerospace tensor by `I_E = C I_A Cᵀ`.

1. Validate inputs, mass > 0, and inertia as in §5. Reject empty input.
2. Build the children with `buildCompoundShape(inputs, recenterToCom = false)`. Give each default child positive mass proportional to the aircraft mass.
3. Compute eigenvectors with the existing engine adapter `src/nim_physics/math/inertia.nim` `symEigen3x3`, which wraps the Cartograph widget. If all off-diagonal elements are zero, use identity and the original diagonal. Otherwise enumerate the six axis permutations in lexicographic order. For each permutation, assign eigenvector columns and flip each column whose dot product with its target axis is negative. If the resulting determinant is negative, flip the column with the smallest absolute alignment (first such column on a tie). Choose the permutation with the largest trace; ties keep the first. Convert with `toQuat`, and if `w < 0` negate the quaternion.
4. Set `massProps` to the given mass, zero COM, the full input tensor, the reordered principal inertias, and `principalRot = q_AP`. Transform every child by `localXf = inverse(transform(q_AP, 0)) * localXf`, recompute `localAabb` with `computeAabb`, rebuild bounds, and rebuild the child BVH with `buildBvhNode` when there are more than four children. Set `recentered = true`.
5. Create the body with `createCompoundBody(built, authoringPos = init.position, authoringRot = init.orientation, ...)`, linear velocity `init.velocity`, world angular velocity from `init.rates`, zero linear and angular damping, gravity scale 1, and `ccdEnabled = true`.

Default collision proxy [P], same as the note 367 probe: fuselage box half-extents (7.5, 1.0, 1.0) m at the origin, 80% of child mass; wing box half-extents (2.0, 0.2, 4.572) m at (−1, 0, 0), 20%. These dimensions do not affect aircraft mass or inertia.
`q_WP = q_WA * q_AP`; recover `q_WA = q_WP * conj(q_AP)`. F-16 principal inertias [C]: 9,478.016, 55,814, 63,117.984 slug·ft²; tilt 1.049162°. Do not change existing `buildCompoundShape` behavior.

## 7. World hooks

Forward-declare the internal hooks near line 281. Add `include ./world_flight` after `include ./world_flex` (line 7316). `world_numerical.nim` is included earlier (488), so forward-declare `flightDiagnostic` before that include.

Internal hooks:
```nim
func flightDiagnostic[T: SomeFloat](w: PhysicsWorld[T]; phase: NumericalPhase): NumericalDiagnostic
proc beginFlightSubstep[T: SomeFloat](w: var PhysicsWorld[T]; h: T; kernel: FlightKernel)
proc stepFlightSubstep[T: SomeFloat](w: var PhysicsWorld[T]; h: T)
proc endFlightSubstep[T: SomeFloat](w: var PhysicsWorld[T]; h: T)
proc finishFlightFrame[T: SomeFloat](w: var PhysicsWorld[T])
proc commitFlightFrame[T: SomeFloat](w: var PhysicsWorld[T])
proc flightDestroyBody[T](w: var PhysicsWorld[T]; h: BodyHandle)
proc hashFlight[T](hs: var StateHasher; w: PhysicsWorld[T])
```

| Location | Change |
|---|---|
| `hasActivePreSolveFields` (6996) | Add `w.flight.liveCount > 0`. |
| `stepPreSolveFieldsSubstep` (7008) | Call `stepFlightSubstep(h)` **first**, before EM, if live flight exists. |
| Serial `runSerialSubsteps` (7508–7511) | After `beginFlexSubstep` and before the body-force loop: `beginFlightSubstep(h, fkSerial)`. |
| Parallel team `substepTeamWorker` (7828–7838) | After the existing flex begin block, if live flight exists: thread 0 calls `beginFlightSubstep(h, fkTeam)`; **all** threads then wait on `bar[].wait(sense)`. The existing `hasActivePreSolveFields` branch then runs the same pre-solve function on thread 0. |
| Island parallel `canRunIslandParallel` (7338) | Add explicit `and w.flight.liveCount == 0`. Worlds with aircraft use the team kernel if eligible, otherwise serial. `islandTaskWorker` is unchanged. |
| `stepPostSolveSubsystemsSubstep` (7323) | Call `endFlightSubstep` **last**. Both serial (7562) and team (8143) paths already call this function. Do not add flight to `hasActivePostSolveSubsystems`. Island exclusion must also come from the explicit check below. |
| `finishStepPostSolve` | After section 4 (`runRotationalCcd`) and before the section 5 pose-commit loop: `finishFlightFrame`. Immediately after the commit loop: `commitFlightFrame`. |
| Sleeping (3437–3445) | An island containing an active aircraft cannot sleep. |
| `destroyBody` (685) | Call `flightDestroyBody(h)` before destroying an alive body. |
| Numerical preflight (8155) | If existing checks pass and `dt > 0`, run `flightDiagnostic(npPreStep)`; a flight diagnostic aborts before advancing and is stored in `w.numerical.last`. |
| `collectStepFault`, `scanWorld` | Append `nsFlight` to `NumericalSubsystem` without renumbering. Before the final return of `scanWorld`, after the fracture scan, scan finite flight state. In `collectStepFault`, report a stored flight fault if no earlier fault exists. |
| `guardedWorldStep` (8210) | Under `npLegacyOff`, still run flight preflight and post-step flight diagnostics when flight exists, and latch flight faults. Other subsystems retain their legacy behavior. |
| `clearNumericalFault` | If the world validates, clear `w.flight.fault` together with the latch. If configuration remains invalid, the pre-step scan must continue to report it. Do not let a stored flight fault permanently block clearing: `clearNumericalFault` rescans current state rather than returning the stored fault. |
| `worldStateHash` (8277) | Append flight hash at the end under the condition in §8. |

Team condition [V]: the default solve order is `soCanonical`, which never selects the team kernel. Tests that require the team kernel must set `cfg.solveOrder = soColoredScalar` (or SIMD), use a pool with more than one thread, create at least one contact, and set `minIntraIslandContacts` to 1.

### 7.1 Substep sequence

Process active aircraft in ascending slot order. Resolve dense indices from generational body handles each time.

1. **Begin substep:** compare the current body state with `checkpoint`. At the first substep of an outer step, any difference is an external edit: add its kinetic and potential change to `dwExternalEdit`. Wake the aircraft with `wakeBody` if asleep. Apply due schedule entries, then run the controller if due. Save the initial state for the substep.
2. The world runs `integrateBodyForces`: gravity and user forces, user torque, gyroscopic update, damping.
3. **Flight:** record base integration energy. Evaluate air data, coefficients, thrust, and moments once from the live pose (`emLivePose`) and current velocities. If strict mode sees an envelope violation, store a fault and apply no further flight impulses.
4. Apply, in order: thrust force, aerodynamic force, aerodynamic moment, engine-momentum moment. Linear update `v += (F / m) h`; angular update `ω += emLiveInvInertiaWorld(i, q_WP) * (M_world * h)`. Never write body force/torque accumulators and never apply gravity here. `flmRigidOnly` skips all four flight loads.
5. Update engine power and actuators as in §4.4. Store telemetry and flags.
6. **End substep:** record kinetic change since flight as `dwOther`, and potential change from the beginning of the substep to the live pose as `dwPotential`. Advance `timeS` once per substep (not per aircraft) by `float64(h)`, increment `substeps`, and store checkpoints.
7. **End frame:** after restitution and CCD, add any remaining kinetic and potential change to `dwOther` and `dwPotential`. After committing poses, add any difference caused by committing the pose to the same two channels and store the committed checkpoint. This prevents commit rounding from being mistaken for an external edit.
8. Contact events are collected after pose commit. At the very end of `finishStepPostSolve`, set `ffContact` for each still-active aircraft if any begin, persist, or hit event in `w.lastContactEvents` involves its body. Clear the current contact flag at the beginning of the next outer step; retain it in sticky flags.

Break serial and team substep loops before a subsequent substep if `w.flight.fault` is not OK, alongside the existing free-surface fault checks. Do not throw exceptions from worker threads.

### 7.2 Energy definitions

Use float64. `E = ½m|v|² + ½ Σ I_p,i ω_p,i² − m g·x`. Compute every kinetic increment from actual stored values as `Σ m(a−b)(a+b)/2` and the equivalent in principal angular components. Use the aircraft's mass and the principal inertia installed at creation.

- Base integration attribution: compute `v_g = v_0 + gravity × gravityScale × h` in float64. If user force is zero, attribute the entire linear base change to `dwGravity`; otherwise attribute `v_0 → v_g` to gravity and `v_g → v_actual` to `dwExternal`. For user torque, compute the angular increment with the cached inverse inertia used by `integrateBodyForces` and attribute that kinetic change to `dwExternal`. The remainder of the base kinetic change, including gyroscopic integration, is `dwBaseRemainder`.
- Physical work: at flight entry, accumulate `h F·v` and `h M·ω` using ground-frame velocities.
- `physicalAbsJ` sums absolute increments of the four physical channels plus `dwOther`, `dwExternal`, and `dwExternalEdit`. `discreteAbsJ` sums absolute increments of every discrete channel.
- Independent `ΔE` = current energy − `initialEnergyJ`.
- Discrete residual = `ΔE − Σ discrete`.
- Physical residual = `ΔE − Σ physical − dwOther − dwExternal − dwExternalEdit`.
- Relative residuals use `ledgerRelativeResidual` from the drivetrain widget: zero/zero → 0; nonzero residual with zero flow → +Inf.

## 8. Hashing and snapshots

Hash flight only if `flight.slots.len > 0` or the environment differs from its default, preserving existing hashes for worlds that never used flight. Append tag `0x464C4754` ("FLGT"), then hash in this order: environment; float64 time; substeps; slot count; for every slot, active flag and generation; for each active slot, body index and generation, dataset digest, principal rotation and inertia, installed inverse mass and inertia, power, surfaces, direct command, mode, load mode, autopilot, controller state, schedule and cursor, flags, last wrench, ledger, and checkpoint. Hash enums, booleans, and integers as uint64; hash strings with their byte length followed by bytes; hash floats through `determinism.update`. Exclude kernel counters because they differ between serial and parallel execution.

Compute each dataset digest once at creation over every numeric aircraft field, table axes and values, name, and revision. Do not hash raw padded object memory.

**Snapshots: explicit failure in DF-1.** If `w.flight.slots.len > 0` or the flight environment is non-default:
- `activeOptionalSubsystems` (snapshot.nim 570) reports `"flight"`.
- `hasActiveOptionalSubsystem` (580) returns true.
- `encodeWorld` (1637) returns `seUnsupportedActiveSubsystem` **even when `allowPartial = true`**, leaving output bytes unchanged. This also covers checkpoints; `tryStepRollback` and `tryStepParallelRollback` therefore return `nfRollbackUnavailable` without stepping.
- No snapshot wire-format change is made in DF-1.

Restoring a snapshot (which in DF-1 cannot contain flight) into a world: clear the destination `flight` in `applySubsystems`, next to the flex restore (3998). The existing legacy partial mode (`legacyPartial`, 3941) also clears flight state, because retaining it would attach aircraft state to restored bodies. Check that a failed restore leaves the destination unchanged, as before.

## 9. Fault behavior

- Invalid API calls (non-finite data, stale ID, invalid schedule, failed trim passed to `initFromTrim`) raise `FlightError` before any mutation and do not latch a world fault.
- Finite commands outside limits are clamped and flagged.
- Pre-step checks for active aircraft: live body handle; dynamic body; gyro mode `gmImplicitEuler`; zero linear and angular damping; gravity scale 1; unchanged inverse mass and inverse inertia; gravity either exactly zero or `(0, −g, 0)` with `g > 0`; an autopilot requires `g > 0`. Reject active `AeroSystem` attachments on the same body, live `VariableMassSystem` vehicles, and `PropulsionSystem` propellers, rudders, and hulls on that body. These are rechecked every outer step because attachments can be added later.
- Runtime faults: non-finite state or derived load, invalid configuration, conflicting attachment, or strict envelope violation. Store a `NumericalDiagnostic` with `nsFlight`, dense body index, and a literal field name. Latch through the world's existing numerical latch.
- Default `step` and `stepParallel` raise `NumericalError` under `npStrict`; `tryStep` and `tryStepParallel` return the diagnostic. Default steps **do not roll back**. Flight faults are enforced under all numerical policies, including `npLegacyOff`.
- A pre-step fault leaves the world unadvanced. A runtime fault stops further substeps; the current partial state remains latched. `clearNumericalFault` resumes only after the underlying state is valid.
- Existing dt behavior remains: finite `dt ≤ 0` returns without advancing; non-finite dt is rejected.

## 10. Trim and controller algorithms

### 10.1 Trim
Convert the aircraft set to float64 and iterate only in float64. Calm air; fixed altitude; engine at steady power.
- Level unknowns: [α, elevator, thrust]. Turns add [β, aileron, rudder].
- Level: φ = β = aileron = rudder = 0, Ω = 0. Turn: `d = +1` right, −1 left; `φ = d acos(1/n)`; `Ω = d g sqrt(n²−1)/V`.
- `θ = atan2(sin φ sin β + cos φ sin α cos β, cos α cos β)`.
- `(p,q,r) = (−Ω sin θ, Ω cos θ sin φ, Ω cos θ cos φ)`.
- Residuals: body acceleration `(F/m + gravity − ω × v)/g`, and angular acceleration `I⁻¹(M − ω × (Iω + H_engine))/(1 rad/s²)`. Level uses forward and vertical acceleration and pitch acceleration; turns use all six.
- Scales: α 0.05 rad, elevator 5°, thrust 5,000 lbf, β 0.02 rad, aileron and rudder 5°. Bounds: α −10…45°, β ±30°, elevator ±24°, aileron ±21.5°, rudder ±30°, thrust −5,000…100,000 lbf.
- Jacobian in scaled coordinates: central difference 0.001 of each scale, shortened at bounds; divide by the actual scaled interval. Gaussian elimination with partial pivoting.
- Limit each scaled Newton step to 3 by scaling the whole vector. Project candidates onto bounds. Try step factors 1, 1/2, … for 12 trials; accept when half squared residual ≤ `cost × (1 − 10⁻⁴ λ) + 10⁻³⁰`.
- Starts: α = 3°, 12°, 25°, −3°, 36°; elevator −2°; thrust 2,200 lbf × n; lateral unknowns zero. At most 40 iterations per start. Stop a start at max residual ≤ 10⁻⁸. If a start stops or exhausts iterations, accept it if max residual ≤ 10⁻⁶; otherwise try the next start.
- Invert engine to get power and throttle. No feasible inverse → `trsInfeasible`, with reason `trnThrustBelowIdle` if required thrust is below the minimum of the three engine knots, otherwise `trnThrustAboveAvailable`. No converged root → `trsNoConvergence`.
- Store the inverted **required** power and throttle. `initFromTrim` rejects non-`trsOk` results and positions whose altitude differs from trim altitude by more than 0.01 m. It initializes surfaces and command to trim controls, power to trim power, body rates to trim rates, and mode to `fcmDirectBypassActuators`. Ground velocity = air-relative velocity + `wind`.

Linearization: float64, calm air, states [V, α, θ, q]; freeze altitude, power, and controls; β, φ, p, r remain zero. Central differences: V 0.003048 m/s; angles and q 10⁻⁴ rad or rad/s. Derivatives:
- body velocity `v_b = V (cos α, 0, sin α)`;
- `v̇_b = F/m + g (−sin θ, 0, cos θ) − ω × v_b`;
- `V̇ = v_b·v̇_b/V`; `α̇ = (v_b.x v̇_b.z − v_b.z v̇_b.x)/(v_b.x²+v_b.z²)`; `θ̇ = q`; q̇ from rotational dynamics.
Compute the four eigenvalues deterministically (for example, characteristic polynomial by Faddeev–LeVerrier and Durand–Kerner with 200 iterations, followed by polishing). Sort by ascending absolute imaginary part, then real part, then descending imaginary part. Report short period as the complex pair with the larger frequency.

### 10.2 Autopilot
Controller rate 60 Hz. Time tolerance `tol = max(10⁻⁹, 4 × epsilon(T) × max(timeS, 1))`. A tick is due when `timeS + tol ≥ nextTick/60`, or when `forceUpdate` is set. At most one update per substep. First update uses dt = 1/60; later updates use elapsed flight time since the previous update. After updating, set `nextTick` to the smallest integer k with `k/60 > timeS + tol`. Forced updates follow the same rule. Hold commands between ticks.

The following is authoritative and follows the tested controller of note 367. Internal controller calculations may use float64 and the imperial constants below, converting inputs and outputs; store state in T. `s = clamp(14364.7796 Pa / max(q̄, 1e-6 Pa), 0.45, 3)`; exactly, 300 lbf/ft².

1. Vertical speed and flight-path angle come from **ground** velocity: `v_z = v_world.y`, `γ = atan2(v_z, hypot(v_world.x, v_world.z))`. If `useAlpha`, clamp the requested α to [−5°,20°] and skip to step 4, leaving the vertical-speed command unchanged. Otherwise `Δh = altitude command − altitude`; in ft/s, raw vertical speed = clamp(0.4 Δh, −105, 135), then limit its magnitude to `sqrt(2 × 7 × |Δh|)` with Δh in ft. Slew the stored vertical-speed command toward it by at most +16 and −13 ft/s² times dt.
2. `a_z = clamp(1.1 (v_z,cmd − v_z), −16, 20)` ft/s². `n = clamp((cos γ + a_z/g) / max(cos φ, 0.15), 0.2, 5)`.
3. Find α on −5, 0, 5, 10, 15, 20° by piecewise inversion of the basic CZ table where `−CZ(α) q̄ S = n m g`. Clamp to −5° or 20° if outside that range.
4. Feedforward elevator: at target α evaluate `Cm(α, δe) + CZ(α)(xcgRef − xcg)` for δe = −24, −12, 0, 12, 24°. If the first value ≤ 0, use −24°; if the last ≥ 0, use 24°; otherwise find the first adjacent pair crossing from positive to ≤ 0 and interpolate.
5. `Ω = g tan(clamp(φ,−1.4,1.4)) / max(V, 100 ft/s)`, `q_ff = Ω cos θ sin φ`, `r_ff = Ω cos θ cos φ`.
6. Elevator, degrees: `δe = δe_ff + s [1.6 (α−α_cmd) + I_α + 1.25 (q−q_ff)]`, clamped to ±24°. Use the old integral for output. Then increment `ΔI = 0.8 (α−α_cmd) dt`; apply it if the output was unsaturated or if the increment moves the output back toward the allowed range; clamp `I_α` to ±15°.
7. `p_cmd = clamp(1.6 wrap(φ_cmd−φ), −1.5, 1.5)` rad/s. `δa = clamp(−s 0.32 (p_cmd−p)[deg/s], ±21.5°)`.
8. `δr = clamp(s [−0.8 β[deg] + 0.35 (r−r_ff)[deg/s]], ±30°)`, using signed wrap to (−π,π].
9. Speed: drag = aerodynamic force projected opposite the air-relative velocity, using current surfaces. Required force = `drag + m g sin γ + m (0.35 (V_cmd−V) + I_v)`. In SI, 0.35 has units 1/s; `I_v` is an acceleration. Invert thrust for required force / max(cos α cos β, 0.5). Then integrate `I_v += 0.04 (V_cmd−V) dt`, clamp to ±8 ft/s², only if throttle is strictly between 0 and 1, or throttle ≤ 0 and speed error > 0, or throttle ≥ 1 and speed error < 0.
10. Below 5 m/s, freeze all controller state, hold the previous bounded command clamped to limits, and flag low speed. If |pitch| > 80° or cos φ < 0.15, flag `ffAttitude`. If any controller output is clamped, flag `ffControlSaturated`.

## 11. Gates

Run every gate in **float32 and float64** unless stated otherwise. Tolerances are [P] unless identified as published. Store reference fixtures as float64. Legacy validation uses `amLegacyF16` and gravity 32.174 × 0.3048 m/s². Unless stated, x_cg = 0.30, world default 60 Hz × 4 substeps.

**G1 — Atmosphere.** Source: S6 US Standard Atmosphere 1976 and cross-checks listed in note 366 §4.

| Mode | Altitude (m) | T (K) | p (Pa) | ρ (kg/m³) | Sound speed (m/s) |
|---|---:|---:|---:|---:|---:|
| Geopotential | 0 | 288.150 | 101325 | 1.2250 | 340.2941 |
| Geopotential | 1000 | 281.650 | 89874 | 1.1116 | 336.434 |
| Geopotential | 5000 | 255.650 | 54019 | 0.73612 | 320.5295 |
| Geopotential | 11000 | 216.650 | 22632 | 0.36392 | 295.0696 |
| Geometric | 0 | 288.150 | 101325 | 1.2250 | 340.29 |
| Geometric | 1000 | 281.651 | 89876 | 1.1117 | — |
| Geometric | 5000 | 255.676 | 54048 | 0.73643 | 320.55 |
| Geometric | 11000 | 216.774 | 22699 | 0.36480 | — |

Temperature absolute error ≤ 0.002 K f64 and ≤ 0.003 K f32; pressure, density, and sound speed relative error ≤ 2×10⁻⁴ f64 and ≤ 3×10⁻⁴ f32. Across geometric altitudes giving H = 11,000 ± 0.01 m f64 (use ±1 m f32), relative pressure and density jumps ≤ 1×10⁻⁵ f64 and ≤ 2×10⁻⁴ f32. Legacy sea-level density differs from 1.225 kg/m³ by ≤ 0.02%. Out-of-range altitudes flag and equal the boundary evaluation.

**G2 — Data and interpolation.** Every node of all 18 aerodynamic tables and 3 engine tables returns exactly the canonical float64 value cast to T. Include a nonuniform two-axis table. At quarter, half, and three-quarter points of every interval, and at 2-D cell centers, error against the weighted corner sum ≤ 10⁻¹² × max(1, |reference|) f64 and ≤ 2×10⁻⁶ × max(1, |reference|) f32. For mirrored pure inputs (β, p, r, aileron, rudder negated), CX, CZ, Cm are unchanged and CY, Cl, Cn reverse sign within 10⁻¹² f64 / 2×10⁻⁶ f32 absolute. Test boundary flags and strict mode at elevator ±24°, ±24.5°, ±25°. The build records a one-time cross-check of embedded values against both external source files, without committing those source files.

**G3 — Engine.** Source S3. Sea level, Mach 0, lbf:
- idle/military/maximum by Mach 0, 0.2, 0.4, 0.6, 0.8, 1.0:
  - idle 1060, 635, 60, −1020, −2700, −3600;
  - military 12680, 12680, 12610, 12640, 12390, 11680;
  - maximum 20000, 21420, 22700, 24240, 26070, 28886.
- Sea level, Mach 0, at power 0, 25, 50, 75, 100%: 1060, 6870, 12680, 16340, 20000 lbf [C from S3 formula].
- Tolerance 0.01 lbf f64, 0.1 lbf f32. Continuity: thrust at 49.999% and 50.001% differs by ≤ 1 lbf.
- Power 75% → 60% command: after one step h = 0.1 s, power = 60 + 15 exp(−0.5), within 10⁻¹⁰ f64 / 10⁻⁴ f32 percentage points.
- Inversion round trip for powers 0, 10, 25, 49, 50, 60, 75, 100 at sea level Mach 0: recovered thrust within the tolerance above. At 50,000 ft, Mach 0, invert the idle thrust 1,860 lbf and obtain power 0; input is valid data, not an error.

**G4 — DAVE-ML 17 check cases.** Source S4, `checkData`, all at V = 300 ft/s; published absolute tolerance 10⁻⁶ per coefficient. Inputs are degrees and rad/s; output coefficients are dimensionless. Evaluate through pure `aeroCoefficients`. f64 absolute error ≤ 10⁻⁶; f32 ≤ 2×10⁻⁵. Rechecked this cycle: the reference calculation agrees with these XML values within 5×10⁻¹⁵ for the stored precision.

| # | α° | β° | p | q | r | δe° | δa° | δr° | x_cg | CX | CY | CZ | Cl | Cm | Cn |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 1 | 5 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0.25 | -0.004 | 0 | -0.416 | 0 | -0.0466 | 0 |
| 2 | 5 | 2.34 | 0 | 0 | 0 | 0 | 0 | 0 | 0.25 | -0.004 | -0.0468 | -0.415306127332 | -0.005616 | -0.0465306127332 | 0.01065792 |
| 3 | 5 | -2.34 | 0 | 0 | 0 | 0 | 0 | 0 | 0.25 | -0.004 | 0.0468 | -0.415306127332 | 0.005616 | -0.0465306127332 | -0.01065792 |
| 4 | 5 | 0 | 3.42 | 0 | 0 | 0 | 0 | 0 | 0.25 | -0.004 | 0.01881 | -0.416 | -0.07182 | -0.0466 | -0.002761764 |
| 5 | 5 | 0 | -3.42 | 0 | 0 | 0 | 0 | 0 | 0.25 | -0.004 | -0.01881 | -0.416 | 0.07182 | -0.0466 | 0.002761764 |
| 6 | 5 | 0 | 0 | 0.98 | 0 | 0 | 0 | 0 | 0.25 | 0.0207757066667 | 0 | -0.996565066667 | 0 | -0.2019104 | 0 |
| 7 | 5 | 0 | 0 | -0.98 | 0 | 0 | 0 | 0 | 0.25 | -0.0287757066667 | 0 | 0.164565066667 | 0 | 0.1087104 | 0 |
| 8 | 5 | 0 | 0 | 0 | 2.92 | 0 | 0 | 0 | 0.25 | -0.004 | 0.139868 | -0.416 | 0.016498 | -0.0466 | -0.0616336858667 |
| 9 | 5 | 0 | 0 | 0 | -2.92 | 0 | 0 | 0 | 0.25 | -0.004 | -0.139868 | -0.416 | -0.016498 | -0.0466 | 0.0616336858667 |
| 10 | 5 | 0 | 0 | 0 | 0 | 12.92 | 0 | 0 | 0.25 | -0.0286033333333 | 0 | -0.514192 | 0 | -0.1834792 | 0 |
| 11 | 5 | 0 | 0 | 0 | 0 | -12.92 | 0 | 0 | 0.25 | -0.02422 | 0 | -0.317808 | 0 | 0.0848125333333 | 0 |
| 12 | 5 | 0 | 0 | 0 | 0 | 0 | 24.1 | 0 | 0.25 | -0.004 | 0.025305 | -0.416 | -0.06266 | -0.0466 | -0.011799842 |
| 13 | 5 | 0 | 0 | 0 | 0 | 0 | -24.1 | 0 | 0.25 | -0.004 | -0.025305 | -0.416 | 0.06266 | -0.0466 | 0.011799842 |
| 14 | 5 | 0 | 0 | 0 | 0 | 0 | 0 | 12.03 | 0.25 | -0.004 | 0.034486 | -0.416 | 0.005614 | -0.0466 | -0.0193462717333 |
| 15 | 5 | 0 | 0 | 0 | 0 | 0 | 0 | -12.03 | 0.25 | -0.004 | -0.034486 | -0.416 | -0.005614 | -0.0466 | 0.0193462717333 |
| 16 | 5 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0.35 | -0.004 | 0 | -0.416 | 0 | -0.005 | 0 |
| 17 | 16.2 | -3.24 | 0.56 | -0.76 | -0.94 | 4.567 | 7.654 | -2.991 | 0.123 | 0.0479499453333 | 0.02735386 | -0.729348525543 | -0.026917840128 | -0.106385857965 | 0.0111836547677 |

**G5 — Level trim.** Legacy atmosphere and gravity, x_cg 0.30.

| Source | Condition | Reference |
|---|---|---|
| Concordia S7 pp. 5–6 | 600 ft/s, 15,000 ft | α = θ = 0.046492 rad |
| Farré S8 eqs. 2.42–2.43 | 160 ft/s, 3,420 ft | α = 35.01°, δe = −11.31°, power 44.62%, throttle 0.6871 |
| Farré S8 eqs. 2.49–2.50 | 200 ft/s, 3,000 ft | α = 22.46°, δe = −6.97°, thrust 6125.9 lbf |
| Computed note 366 | 502 ft/s, 0 ft | α = 2.2571°, δe = −1.9309°, throttle 0.14852, thrust 2266.4 lbf |
| Computed note 366 | 500 ft/s, 10,000 ft | α = 3.5997°, δe = −2.2525°, throttle 0.18217, thrust 2081.9 lbf |
| Computed note 366 | 600 ft/s, 15,000 ft, **ISA default** and default gravity | α = 2.6723° |

α within 0.02°, elevator within 0.05°, throttle within 0.005, power within 0.1 percentage point, thrust within 0.5%. Recompute residuals in target T using returned power and surfaces: max normalized residual ≤ 10⁻⁴ f64, ≤ 10⁻³ f32. For the ISA row, use the default atmosphere and g = 9.80665. Trim at 40 ft/s, 3,000 ft returns non-ok, and `initFromTrim` rejects it. CG 0.30 for Concordia is inferred from the match (note 366).

**G6 — Longitudinal modes.** Concordia S7 at 600 ft/s, 15,000 ft: short period −0.90832 ± 1.4472i s⁻¹, ζ = 0.5325, ωn = 1.70863 rad/s. Natural frequency and damping ratio within 1% f64 and 3% f32. Do **not** gate on Concordia's printed phugoid; note 366 found it inconsistent with the printed matrix.
- Regression [C, notes 366 and 358]: short period −0.908132 ± 1.447111i; phugoid −0.005719 ± 0.066150i. At 502 ft/s sea level, short period −1.2036 ± 1.4920i, phugoid −0.008726 ± 0.07398i. For each mode, natural-frequency error ≤ 1% f64 / 3% f32. For phugoid real parts, absolute error ≤ 0.0005 s⁻¹ f64 / 0.0015 s⁻¹ f32.
- CG 0.35 and 0.38 at 502 ft/s, sea level: each has a positive real eigenvalue. Reference +0.0976 and +0.6563 s⁻¹ [C], within 5%.
- ISA 600 ft/s, 15,000 ft: short period −0.9067 ± 1.4460i [C], 1% f64 / 3% f32 on natural frequency.

**G7 — Steady turns.** Legacy atmosphere and gravity. Commanded n fixes bank to ±acos(1/n).

| n | V (ft/s) | h (ft) | α° | δe° | throttle | Turn rate (°/s) |
|---:|---:|---:|---:|---:|---:|---:|
| 2 | 600 | 10000 | 5.232 | −3.190 | 0.3627 | 5.322 |
| 3 | 700 | 5000 | 4.750 | −3.208 | 0.4636 | 7.449 |
| 4 | 800 | 3000 | 4.467 | −3.191 | 0.5739 | 8.924 |
| 6 | 850 | 3000 | 6.385 | −4.088 | 0.7946 | 12.830 |
| 9 | 900 | 0 | 8.056 | −5.064 | 0.9243 | 18.320 |

Sources: computed notes 366–367, reusing corrected above-military thrust; these are not published flight-test values. Right turns match the table with G5 tolerances; all cases satisfy G5 residual limits. Bank within 0.05°; turn rate equals `g sqrt(n²−1)/V` within 0.1%. Repeat left turns. With engine momentum set to zero, left and right turns mirror within 0.02° for angles and 0.001 for throttle. With engine momentum enabled, exact mirroring is not required: the note 367 probe found small differences (2 g sideslip −0.0408° right versus +0.0421° left); require α and elevator differences ≤ 0.02° and throttle ≤ 0.001. The 9 g case must return ok in this reduced model; it is not a structural claim. **Infeasible gate:** 4 g, 700 ft/s, 30,000 ft returns `trsInfeasible`, required thrust 17,154.3 lbf ± 0.5% [C, note 367].

**G8 — Principal frame and gyroscopic motion.** Create an F-16 at heading 37°, pitch 12°, bank −48°. Compare collider world points with authored points: ≤ 10⁻¹⁰ m f64 at a local origin, ≤ 10⁻³ m f32. Reconstruct world inertia and compare with the rotated full input tensor: max element error ≤ 10⁻¹⁰ relative to the largest inertia f64, ≤ 10⁻⁵ f32. Body origin equals input CG within the position tolerance.
- Torque-free: `flmRigidOnly`, zero gravity, initial aerospace rates (1.2, 0.5, 0.4) rad/s, 2 s, 60 Hz, 1, 4, 16 substeps. Compare with an independent float64 RK4 integration of `Iω̇ = −ω × Iω` at 1/1920 s: final angular-rate error ≤ 0.05 rad/s f64 at 4 substeps and ≤ 0.06 rad/s f32. The double-counting error would be substantially larger; also run the same initial condition in a plain rigid body with identical principal inertia and orientation, and require angular rates to agree within 10⁻¹² f64 / 10⁻⁶ f32 rad/s. Raw rotational energy loss decreases from 1 to 4 to 16 substeps.

**G9 — World integration and energy.** Start from legacy trim at 600 ft/s, 15,000 ft, bypass actuators, 10 s, through `w.step`. At 4 substeps, altitude drift ≤ 1 m and speed drift ≤ 0.2 m/s f64; ≤ 3 m and ≤ 0.5 m/s f32.
- Run f64 at 1, 2, 4, 8 substeps. Note 367 probe (fixed trim thrust) measured altitude errors 0.4633, 0.2316, 0.1158, 0.0579 m and physical residuals about 140.5, 70.2, 35.1, 17.5 kJ. These are guidance, not exact fixtures, because DF-1 includes engine dynamics.
- Physical closure ≤ 0.5% f64 and ≤ 1.5% f32 at 4 substeps. f64 convergence order of the absolute physical residual, using `estimateConvergenceOrder`, in [0.8, 1.2].
- Discrete closure: |residual| ≤ 10⁻¹⁰ × `discreteAbsJ` + 1 J f64; ≤ 10⁻⁵ × `discreteAbsJ` + 20,000 J f32. The f32 floor accounts for position rounding at altitude; report absolute joules.
- Contact case: place an aircraft with its CG 3 m above the top of a static flat box, use `flmRigidOnly`, and run 2 s with gravity. It must contact the ground, set `ffContact`, remain finite, and satisfy discrete closure; `dwOther` must be nonzero.
- External edit: between steps, change linear velocity with `setBodyLinVel` by +1 m/s along world X. The next step records the corresponding change in `dwExternalEdit`, and discrete closure still holds.
- Wind: initialize with wind (3, 0, 5) m/s using the `wind` argument of `initFromTrim`. Initial α and β match trim within 10⁻⁶ rad f64 / 10⁻⁵ rad f32. After 2 s, the stored wrench matches an independent evaluation for the recorded entry state; additionally, a pure wrench test with the same air-relative velocity gives identical results.

**G10 — Controller, schedules, sleeping.**
- Run 2 s of autopilot for each outer rate 24, 30, 48, 60, 120, 240 Hz and substeps 1 and 4. The first controller update is at t = 0; no update occurs at t = 2. For internal steps that divide 1/60 s (60, 120, 240 Hz, both substep counts), expect exactly 120 updates. At 24 Hz × 1 substep, every substep updates once: 48 updates. For all combinations, 48 ≤ updates ≤ 120, and state remains finite.
- A schedule entry at 0.5 s changes the command at the first substep whose start time is ≥ 0.5 s − tolerance.
- Saturating commands (altitude ±100,000 m, bank ±170°, speed 1,000 m/s, then reverse) keep surfaces within limits and both integrals within their bounds.
- Sleeping: enable sleeping and run a trimmed airborne aircraft for 5 s; it remains awake. Also, with zero gravity and `flmRigidOnly`, start an aircraft completely at rest with sleeping enabled and run 5 s; it remains awake.
- CG 0.35 and 0.38: initialize level trim at 502 ft/s sea level, perturb pitch by +1°, and run the autopilot holding altitude and speed for 10 s. The aircraft remains finite, |pitch| < 30°, and altitude stays within 100 m of the start.

**G11 — Hashing, lifecycle, snapshots.**
- Two identical 2 s runs give identical `worldStateHash`. Changing only engine power, a surface deflection, or an autopilot command between two otherwise identical worlds changes the hash after one step.
- A world that never used flight produces the same hash as the pre-DF-1 implementation. The build records this baseline hash from a fixed non-flight scene before editing and asserts equality afterward.
- Create a dummy body, aircraft A, aircraft B; destroy the dummy body (causing arena swap removal) and verify both aircraft still resolve. Destroy aircraft A; its ID becomes stale; reuse of its body slot by a new body does not revive it. `removeAircraft` on B leaves a normal rigid body.
- `saveWorldBytes` with flight returns `seUnsupportedActiveSubsystem` and empty data, for both `allowPartial` values. A full snapshot saved from a non-flight world restores into a flight world and clears flight state. Rollback step on a flight world returns `nfRollbackUnavailable` and leaves the hash unchanged.

**G12 — Faults.** NaN and ±Inf commands, initial states, wind, and table entries raise `FlightError` without changing the hash. Zero/negative mass, asymmetric or non-positive inertia, non-monotonic axes, and stale IDs are rejected. Finite commands beyond limits clamp and flag. Changing gyro mode to `gmNone` or `gmSplitting`, setting damping, or attaching an `AeroSystem` lifting surface causes a pre-step fault before advancing. Strict boundary mode with α = 50° causes a latched fault. `tryStep` returns the diagnostic; a subsequent normal step remains faulted. Fix a configuration fault and confirm `clearNumericalFault` succeeds. Finite dt ≤ 0 does not advance.

**G13 — Actual parallel kernels.** Create two separated aircraft and, far from them, two stacks of boxes resting on static ground so contacts exist. Set `soColoredScalar`, `minIntraIslandContacts = 1`, `minParallelPairs = 1`, and run a 4-worker pool for 3 s. Assert `flightKernelSubsteps(fkTeam) > 0`. Compare serial and parallel hashes every 30 outer steps: bit-identical. Run another world with several separated islands, two aircraft among them, and a configuration otherwise eligible for island parallelism; assert identical results to serial and that team plus serial flight-substep counters equal the total substeps. Removing every aircraft from that world must allow the existing island-parallel path to be selected again; verify continued finite stepping and equality with serial.

**G14 — f32/f64 agreement and allocations.** Compare the G9 10 s trim run between f32 and f64: altitude difference ≤ 2 m, speed difference ≤ 0.5 m/s. Warm a flight world for 60 outer steps, then run 120 steps and verify zero flight-related heap allocations using the same allocation-statistics method as existing engine tests. Exclude hashing and snapshot calls from this measurement.

**G15 — Adversarial sweep.** For each precision run 48 cases through `w.step`, 2 s each, without ground.
- Airspeed m/s: 0, 0.001, 1, 5, 50, 100, 153, 250, 330, 400.
- Altitude m: −1001, −1000, 0, 150, 1000, 5000, 10999, 11000, 11001, 15240, 15241, 20000, 20001.
- Mass ratio: 0.7, 0.85, 1.0, 1.15, 1.3; scale inertia proportionally.
- CG: 0.25, 0.30, 0.35, 0.38, 0.39.
- Outer rate Hz: 24, 30, 48, 60, 120, 240.
- Substeps: 1, 2, 4, 8.
- Initial attitude/flow (α°, β°, bank°): (−180,0,0), (−90,0,0), (−10,−30,0), (0,0,0), (45,30,0), (90,0,0), (180,0,0), (0,0,180), plus vertical climb and vertical dive (pitch +90° and −90°, α = β = 0).
- Commands: neutral; full positive; full negative; beyond limits (throttle −0.1, all surfaces twice their positive limits); beyond limits (throttle 1.1, all surfaces twice their negative limits); alternating between full positive and full negative every 0.25 s; autopilot.

For cases k = 0…13 and dimension d = 0…7, in the order listed, choose index `(k + 3d) mod length`. This covers every value. For k = 14…47, choose each dimension with xorshift32, seed `0x358DF1`: `x ^= x << 13; x ^= x >> 17; x ^= x << 5`, using 32-bit arithmetic.
Every finite case must remain finite, with no unexpected numerical fault, quaternion norm error ≤ 10⁻⁶ f32 / 10⁻¹² f64, and surfaces and power within limits. Check initial pure-evaluation flags for every case. Also evaluate pure aerodynamics at every α and β breakpoint and at the adjacent representable floating-point values.
For 12 cases chosen as k = 0, 4, …, 44, rerun with the parallel team setup of G13 and require identical hashes for each precision. Add the same ground and contact bodies to the serial comparison world.

**G16 — Regression and packaging.** Existing non-flight tests remain green. Run the normal full suite only as part of the build wake's final verification, through the repository's locked test runner. `nimble install` dry-run or the existing package verification must include the attribution file. Extract nothing into Cartograph until all gates pass.

**G17 — Realistic proof-of-viability scene:** §12.

## 12. Proof-of-viability scene: F-16, 180 s

Two F-16s fly for 180 s over a flat static ground whose top is Y = 0. Aircraft A: reference mass, starts at (0, 300, −500) m. Aircraft B: 1.15× mass and inertia, starts at (0, 300, +500) m and flies mirrored bank commands. Both start trimmed at 85 m/s, heading north, x_cg = 0.30, ISA geometric atmosphere, g = 9.80665, constant mass. Add two small boxes resting on the ground near (0, 0, 5000) m, far from both flight paths, to provide contacts for the parallel team kernel. Set `soColoredScalar`, `minIntraIslandContacts = 1`, and use 4 workers for `stepParallel`. Assert that the team kernel actually ran.

Default: 60 Hz outer steps, 4 substeps, 10,800 outer steps. All stepping goes through public `step` or `stepParallel`.

| Time (s) | Phase | Altitude (m) | Airspeed (m/s) | Bank A (B opposite) |
|---|---|---:|---:|---|
| 0–20 | level acceleration | 300 | 160 | 0 |
| 20–50 | climb | 1000 | 175 | 0 |
| 50–70 | 2 g turn | 1000 | 175 | +60° |
| 70–90 | recovery and acceleration | 1000 | 230 | 0 |
| 90–110 | 3 g turn | 1000 | 230 | −acos(1/3) |
| 110–130 | 4 g turn | 1000 | 235 | +acos(1/4) |
| 130–140 | recovery | 1000 | 220 | 0 |
| 140–170 | descent | 400 | 200 | 0 |
| 170–180 | final level flight | 400 | 180 | 0 |

These commands are [P], taken from the note 367 controller prototype. This cycle, an independent Python midpoint run with ISA atmosphere and g = 9.80665 gave, for mass ratios 1.0 / 1.15 [C]: speed at 20 s 163.58 / 163.55 m/s; altitude at 50 s 997.86 / 997.96 m; mean loads in the last 10 s of turns 1.994, 2.982, 3.932 / 1.992, 2.984, 3.941 g; final altitude 398.17 / 398.35 m; minimum altitude 297.76 / 298.16 m. Those runs did not use PhysicsWorld.

Required runs:
1. f64 and f32, full 180 s, parallel baseline.
2. f64 and f32, full 180 s serial rerun of the baseline, for deterministic comparison.
3. f64 and f32 crosswind variant, full 180 s, parallel: constant wind (0, 0, 5) m/s; initialize ground velocity as air-relative trim velocity plus wind.
4. f64 rate variants: 30 Hz × 8 substeps and 120 Hz × 2 substeps (same internal rate), parallel, full 180 s; plus one f64 60 Hz × 8 substeps run to check energy refinement. If the runtime budget is at risk, the 30 Hz, 120 Hz, and refinement runs remain mandatory at build time but may run only when `DF1_EXTENDED=1` afterward; the two precision baseline pairs and crosswind runs always remain in the default suite.

Record at 10 Hz, 1,801 samples per aircraft including t = 0 and t = 180: time, phase, position, ground speed, true airspeed, altitude, α, β, bank, pitch, Mach, throttle, power, thrust, three surface deflections, load factors, flags. At the end record for each aircraft: initial and final energy, ΔE, every physical and discrete ledger channel, absolute and relative discrete and physical residuals, minimum altitude, α range, maximum |β| and Mach, kernel counters, final hash, and wall time. Print a summary and write CSV/JSON only to a directory given by the example or test environment (`DF1_OUTPUT_DIR`), defaulting for the example to `build/df1/`. Do not commit generated traces; put the measured summary in the build note.

Pass criteria, for **both aircraft** in every baseline run:
1. Airspeed gain from 0 to 20 s ≥ 50 m/s.
2. Altitude at 50 s: 1,000 ± 30 m.
3. During 60–70, 100–110, and 120–130 s: mean `nz` within ±0.3 g of 2, 3, and 4 respectively; |β| ≤ 2°; altitude within ±40 m of 1,000 m. Mean bank has the commanded sign.
4. At 180 s: altitude 400 ± 40 m; |bank| ≤ 5°.
5. Throughout: altitude > 150 m, α within [−5°, 20°], Mach ≤ 0.95; no NaN/Inf; no damping or sleeping; no ground contact; none of the envelope flags for α, β, elevator, aileron, rudder, atmosphere, engine altitude, or Mach, and no low-speed flag.
6. Discrete closure as G9, with the f32 absolute floor increased to 100,000 J for the 180 s scene. Physical closure ≤ 0.5% f64 and ≤ 1.5% f32. If normalization is zero/zero, it passes only when residuals are zero.
7. Serial and parallel final hashes, and hashes sampled every 30 s, are bit-identical at the same precision. There is no pre-existing golden hash for this new feature: the build records the measured f32 and f64 hashes in the build note and adds them as regression constants to the test, with a comment naming the platform.
8. f32 versus f64, comparing corresponding 10 Hz samples: airspeed RMS difference ≤ 2 m/s and altitude RMS difference ≤ 10 m.
9. Crosswind: criteria 1–6, same limits.
10. Rate variants: criteria 1–6. Refinement from 4 to 8 substeps at 60 Hz reduces each aircraft's absolute physical energy residual, or leaves it below 1,000 J.

f32 position precision: the aircraft travels roughly 35 km north in 180 s, where one float32 ulp is a few millimetres. Do not relocate the origin during the run; record the observed drift.

## 13. Cartograph reuse and extraction

`.cartograph/departments` and `.cartograph/library` were already linked. Rechecked the library and repo copies; no generic nonuniform multilinear interpolation or trim/PID widget was found. Import live code; do not copy widgets or edit `.cartograph/library/`.

| Build use | Import path and symbols |
|---|---|
| Atmosphere | `cg/universal_aerodynamics3d_nim/src/aerodynamics3d_lib`: `IsaState`, `evalIsa1976`, `sutherlandViscosity` |
| Principal inertia | `cg/universal_inertia3d_nim/src/inertia3d_lib`, through `src/nim_physics/math/inertia.nim`: `symEigen3x3`, `diagonalInertia`, `inertiaWorldInv` |
| Orientation | `cg/universal_quat3d_nim/src/quat3d_lib`, through `src/nim_physics/math/quat.nim`: quaternion multiplication, `conj`, `rotate`, `quatFromAxisAngle`, `toQuat` |
| Gyroscopic motion | Existing world integrator, using `cg/universal_rigid_rotation_nim/src/rigid_rotation_lib`; no second gyro term |
| Actuator limits | `cg/universal_variable_mass3d_nim/src/variable_mass3d_lib`: `gimbalStep` |
| Hashing | `cg/universal_fp_state_hash_nim/src/fp_state_hash_lib`, through `src/nim_physics/determinism`: `initStateHasher`, `update`, `updateUint64`, `finish` |
| Finite checks | `cg/universal_finite_check_nim/src/finite_check_lib`: `isFiniteBits`, `allFinite3`, `allFinite4`, `allFinite` |
| Energy normalization | `cg/universal_drivetrain_nim/src/drivetrain_lib`: `ledgerRelativeResidual` |
| Tests | `cg/universal_curve_validation_nim/src/curve_validation_lib`: `DataPoint`, `initReferenceCurve`, `evalCurve`, `estimateConvergenceOrder` |
| Body handles | Existing `BodyHandle`, backed by `cg/universal_gen_arena_nim/src/gen_arena_lib` |

Extract afterwards, only after validation, as new Cartograph proposals without changing production deployments, releases, or merges:
1. `universal-multilinear-table-nim` from `flight/aero_tables.nim`: generic 1-D/2-D nonuniform tables with exact nodes, clamp-and-flag and strict policies. Extend to 3-D there if DF-2 needs it. Tests: G2.
2. `universal-bounded-newton-nim` from the dense solver in `flight/trim.nim`: small fixed-size scaled Newton solve with partial pivoting, projected bounds, and backtracking. Keep F-16 residuals outside the widget.
3. Optionally `universal-lagged-actuator-nim` from the combined first-order lag and rate limit, built on the existing gimbal function.
After extraction, change the engine to import the extracted `cg/.../src/...` module and remove the original implementation.

## 14. Test runtime budget

The existing cycle-357 Nim probe executed its whole set of ten-second and two-second cases very quickly; three invocations took 0.211 s in total [C]. Production flight adds engine dynamics, control, and ledger work, and threaded runs add synchronization, so the following are limits, not predictions.

| Test file | Default runtime limit, release |
|---|---:|
| `tests/test_df1_model.nim` | 10 s |
| `tests/test_df1_world.nim` | 20 s |
| `tests/test_df1_scene.nim` | 40 s |
| Total DF-1 | **70 s** |

Extended scene runs have a separate 60 s limit. Add measured timings to `tests/time_budget.tsv`. If a limit is exceeded, first remove redundant repeated runs or optimize allocations and repeated lookups; do not shorten the 180 s scene, drop either precision, or skip the parallel comparison. Keep compilation separate from runtime reporting.

## 15. Build order and change control

Build order: tables and atmosphere → aircraft data and engine → compound override → world hooks and ledger → hashing and faults → trim → controller → tests and scene. If the build wake runs out of time, do not ship a partial flight system that silently loses state. Any change to a frozen public signature, gate tolerance, or scope must be recorded in the build note with the reason. Remaining unverified item: original Stevens & Lewis book values (OQ-DF-14); the published Concordia and Farré values are sufficient for DF-1.
