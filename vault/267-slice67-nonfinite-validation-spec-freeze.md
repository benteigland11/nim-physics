# 267 — Slice 67 Spec Freeze: World-Wide Non-Finite Input Validation & Graceful Step Failure

**Cycle 266 (Slot 2 — Spec freeze for Build Slice 67, Odd Hardening Track).** Baseline commit `8c9f899`. Builds on Notes 265 and 266. **SPEC FROZEN.** The Cycle 267 build implements this note as written. All line numbers refer to `8c9f899`.

## 0. Decisions

- Validation is **on by default** in every build mode, including release and danger.
- Default error mode is a catchable `NumericalError`. No automatic reset, clamping, or per-body quarantine.
- No default global magnitude bound. Orbital fixtures with radius 1.496e11 and μ = 1.327e20 must continue to run (Note 266).
- Both defensive crash fixes (§6) and world validation are required.
- World validation applies to `PhysicsWorld`. Standalone low-level math, collision queries and subsystem steppers keep their public behavior, except for the crash-prevention changes in §6.

### Confirmatory probe: huge `dt` (OQ-S67-1)
`vault/prototypes/cycle266_hugedt_probe.nim`; output in `vault/prototypes/cycle266_hugedt_probe.release.txt`. Same 513-body scene as Note 266 (512 dynamic boxes plus ground), 4 workers, one step after 2 warm-up steps.

| Precision | dt | CPU time | Broad-phase pairs | Bodies with non-finite pos/linVel |
|---|---|---:|---:|---:|
| f64 | 1/60 | 0.00129 s | 512 | 0 |
| f64 | 1 | 0.00416 s | 608 | 0 |
| f64 | 1e20 | 0.586 s | 77,088 | 0 |
| f64 | 1e30 | 0.527 s | 77,088 | 0 |
| f32 | 1/60 | 0.00138 s | 512 | 0 |
| f32 | 1 | 0.00208 s | 512 | 0 |
| f32 | 1e20 | 0.487 s | 117,632 | 512 |
| f32 | 1e30 | 0.499 s | 117,632 | 512 |

Every recorded single step returned. The huge step greatly increases the number of broad-phase pairs, consistent with the swept AABB expansion by `linVel * dt` in `refreshBroadphaseParallel` (`dynamics/world.nim:6900–6906`), and explains how a five-step case can exceed 5 s. A separate serial f64 run at 1e20 also returned (0.369 s CPU, 77,088 pairs). **Decision:** no default limit on finite `dt`, since orbital and other users may take large steps; add an opt-in `maxDt`. Post-step validation catches the f32 overflow.

## 1. Files

| File | Change |
|---|---|
| `cg/universal_finite_check_nim/` | New Cartograph widget `universal-finite-check-nim` v1.0.0 (§10). |
| `cg/universal_spatial_hash3d_nim/` | Upgrade to v1.2.0 (§6). |
| `src/nim_physics/numerical_validation.nim` | New low-level module: types, atomic event recorder, description, widget access. Imports only std and the finite-check widget. |
| `src/nim_physics/dynamics/world_numerical.nim` | New file **included** by `world.nim` after the `PhysicsWorld` type and before body creation; contains scans. Inclusion avoids a circular import. |
| `src/nim_physics/dynamics/world.nim` | World state, guards, atomic APIs, callbacks, geometry revalidation. |
| `src/nim_physics/dynamics/snapshot.nim` | Reject saving non-finite data; restore interaction; opt-in rollback steps. |
| `src/nim_physics/collision/analytic.nim` | Box-box fallback. |
| `src/nim_physics/fluid/eulerian_grid.nim` | Safe substep-count conversion (§6). |
| `src/nim_physics/fluid/multiphysics_world.nim` | Validate coupler arguments and restore gravity on error. |
| `src/nim_physics.nim` | Import and export `numerical_validation`. |

`src/nim_physics/validation.nim` already exists for curve validation; do not reuse or replace it.

## 2. Public API

`src/nim_physics/numerical_validation.nim`:
```nim
type
  NumericalPolicy* = enum
    npStrict = 0       ## default: raise NumericalError
    npSkipReported     ## step failures return normally and store the diagnostic
    npLegacyOff        ## opt out of all new validation checks

  NumericalPhase* = enum
    npPreStep, npPostStep, npApi, npCallback

  NumericalFault* = enum
    nfNone, nfNonFinite, nfOutOfRange, nfInvalidRotation,
    nfDegenerateCollision, nfRollbackUnavailable

  NumericalSubsystem* = enum
    nsNone, nsTime, nsConfig, nsBody, nsJoint,
    nsStaticMesh, nsHeightField, nsCompound,
    nsArticulation, nsGranular, nsMpm, nsEulerian,
    nsRod, nsEm, nsAero, nsVehicle, nsOrbital, nsMarine, nsMooring,
    nsPropulsion, nsFracture, nsCallback, nsCollision, nsFragment

  NumericalRollback* = enum
    nrNone, nrRestored, nrRestoreFailed

  NumericalDiagnostic* = object
    fault*: NumericalFault
    phase*: NumericalPhase
    subsystem*: NumericalSubsystem
    index*: int32       ## dense body index or subsystem/collection index; -1 if none
    subIndex*: int32    ## first nested sequence/array index; -1 if none
    handle*: uint64     ## packBodyHandle for nsBody and friction callbacks; otherwise 0
    field*: cstring     ## compile-time literal naming the checked field; nil/"" on success
    component*: cstring ## compile-time literal naming the leaf component; nil/"" if scalar
    rollback*: NumericalRollback

  NumericalError* = object of ValueError
    diagnostic*: NumericalDiagnostic

  NumericalConfig*[T: SomeFloat] = object
    policy*: NumericalPolicy
    maxMagnitude*: T    ## 0 disables; finite > 0 bounds selected kinematic state
    maxDt*: T           ## 0 disables; finite > 0 bounds a positive time step

func defaultNumericalConfig*[T: SomeFloat](): NumericalConfig[T]
func isOk*(d: NumericalDiagnostic): bool {.inline.}
func describe*(d: NumericalDiagnostic): string
```

- `defaultNumericalConfig[T]()` returns `npStrict`, 0, 0. A zero-initialized `PhysicsWorld` is therefore strict.
- `describe` returns `"ok"` for `nfNone`; otherwise `"<phase> <fault> <subsystem>[<index>].<field>"`, followed by `"[<subIndex>]"` when `subIndex >= 0`, `".<component>"` when non-empty, and `" rolled back"` or `" rollback failed"` when applicable. Only failures allocate strings.
- `field` and `component` identify the first offending scalar in declaration order. `component` is the leaf name (`x`, `y`, `z`, `w`, or a nested field), matching `vault/prototypes/cycle265_validate.nim`. Do not build heap strings during a successful scan.

World API (`src/nim_physics/dynamics/world.nim`):
```nim
proc setNumericalConfig*[T: SomeFloat](w: var PhysicsWorld[T]; cfg: NumericalConfig[T])
proc setNumericalPolicy*[T: SomeFloat](w: var PhysicsWorld[T]; policy: NumericalPolicy)
func numericalConfig*[T: SomeFloat](w: PhysicsWorld[T]): NumericalConfig[T]
func lastNumericalDiagnostic*[T: SomeFloat](w: PhysicsWorld[T]): NumericalDiagnostic
func isNumericallyFaulted*[T: SomeFloat](w: PhysicsWorld[T]): bool
func checkWorldFinite*[T: SomeFloat](w: PhysicsWorld[T]; dt: T;
                                     phase: NumericalPhase = npPreStep): NumericalDiagnostic
proc clearNumericalFault*[T: SomeFloat](w: var PhysicsWorld[T]): NumericalDiagnostic

proc step*[T: SomeFloat](w: var PhysicsWorld[T]; dt: T)                         # existing
proc stepParallel*[T: SomeFloat](w: var PhysicsWorld[T]; dt: T; pool: var ForkJoinPool;
                                 pCfg: ParallelWorldConfig = defaultParallelWorldConfig()) # existing
proc tryStep*[T: SomeFloat](w: var PhysicsWorld[T]; dt: T): NumericalDiagnostic
proc tryStepParallel*[T: SomeFloat](w: var PhysicsWorld[T]; dt: T; pool: var ForkJoinPool;
                                    pCfg: ParallelWorldConfig = defaultParallelWorldConfig()): NumericalDiagnostic

proc markStaticGeometryDirty*[T: SomeFloat](w: var PhysicsWorld[T])
proc revalidateStaticGeometry*[T: SomeFloat](w: var PhysicsWorld[T]): NumericalDiagnostic
```

Rollback API (`src/nim_physics/dynamics/snapshot.nim`; this module imports `world`):
```nim
proc tryStepRollback*[T: SomeFloat](w: var PhysicsWorld[T]; dt: T;
                                    cp: var WorldCheckpoint[T]): NumericalDiagnostic
proc tryStepParallelRollback*[T: SomeFloat](w: var PhysicsWorld[T]; dt: T;
    pool: var ForkJoinPool; cp: var WorldCheckpoint[T];
    pCfg: ParallelWorldConfig = defaultParallelWorldConfig()): NumericalDiagnostic
```

Configuration rules:
- `setNumericalConfig` rejects a non-finite or negative `maxMagnitude` or `maxDt` with `NumericalError` (`npApi`, `nsConfig`, field `"maxMagnitude"` or `"maxDt"`), before changing anything. Negative zero is treated as zero.
- Changing policy never clears a latched fault.
- `checkWorldFinite` is read-only and checks even when the policy is `npLegacyOff`. It ignores the latch. Passing `npApi` or `npCallback` runs the pre-step checks and labels the result with the requested phase.
- `npLegacyOff` disables the pre-step, post-step, callback, registration, setter and snapshot-save checks added by this slice. The defensive collision/hash fixes remain active in every policy.

Add one private field to `PhysicsWorld` after line 222:
```nim
numerical: NumericalState[T]
```
`NumericalState[T]` contains `cfg: NumericalConfig[T]`, `last: NumericalDiagnostic`, `latched: bool`, `geometryDirty: bool`, validated counts for the three geometry collections, two `Atomic[uint64]` event keys (`callbackKey`, `collisionKey`), and one private fragment diagnostic. A Cycle 266 compile probe confirmed that an object containing `Atomic[uint64]` can be copied with Nim 2.4.4.

## 3. Step sequence and error behavior

Rename the existing bodies to private `stepUnchecked` and `stepParallelUnchecked`. Both public entry points and both `try` entry points call one shared internal guard. Run validations on the calling thread, before dispatching workers and after all workers have joined. Do not scan the whole world on each substep.

1. If policy is `npLegacyOff` and the world is not latched: run the original body and return ok.
2. If `dt` is non-finite: pre-step fault `nfNonFinite`, `nsTime`, field `"dt"`. This applies to NaN, +Inf and −Inf.
3. If `dt <= 0`: return ok immediately without changing the world or its diagnostic, as today.
4. If latched: return/raise the stored original diagnostic unchanged. Do not advance. This includes a world switched to legacy mode after latching.
5. If `maxDt > 0` and `dt > maxDt`: pre-step fault `nfOutOfRange`, `nsTime`, `"dt"`. Equality is allowed.
6. Run the pre-step scan (§4). On failure: store the diagnostic and reject.
7. Reset both per-step event keys and the fragment diagnostic. Install the collision-fault sink (§6). Run the original step body inside `try/finally` to restore the previous sink.
8. Select faults in fixed priority: recorded callback fault; internal fracture-fragment fault; post-step scan fault; recorded box-box fallback fault.
9. If a fault exists: store it, set `latched = true`, and raise or return according to policy.
10. Otherwise: reset `last` to ok and return ok.

### Delivery and recovery
- `step` and `stepParallel`: `npStrict` raises `NumericalError`; `npSkipReported` returns normally and stores the diagnostic. In skip mode, no further positive step occurs while latched.
- `tryStep` and `tryStepParallel`: never raise `NumericalError`, under any policy; return the identical diagnostic.
- Other exceptions, including those raised by user callbacks, propagate unchanged.
- **Pre-step rejection is not latched.** The only world change is the diagnostic: no callback, no broad phase, no clearing of `lastBrokenJoints`, no force clearing. The caller corrects the field and retries.
- **Post-step and callback faults latch.** By default the world retains the advanced state for inspection. No per-step checkpoint is taken.
- `clearNumericalFault` runs the pre-step scan with `dt = T(1)/T(60)`, forces a static-geometry scan, and runs the post-step scan. If any check fails, return the first fault and leave the latch set. If all pass, clear the latch and last diagnostic, mark geometry clean, and return ok.

### Opt-in rollback
- Reject non-finite `dt` first. For finite `dt <= 0`, return ok without touching `cp`.
- If latched, or if the pre-check fails, return that diagnostic without touching `cp`.
- Otherwise save a strict checkpoint into `cp` with `saveCheckpoint(w, cp)` (default flags, `allowPartial = false`). If saving fails, do not advance; store and return `nfRollbackUnavailable`, `npPreStep`, `nsNone`, field `"checkpoint"`. Eulerian worlds and anonymous-wind worlds cannot use this API; callers may keep a full in-memory copy instead.
- Run the guarded step. On a latched fault, restore `cp`. If restore succeeds, the latch clears and `lastNumericalDiagnostic` becomes ok; the returned diagnostic keeps the original fault with `rollback = nrRestored`. If restore fails, return the original diagnostic with `nrRestoreFailed` and keep the latch.
- These functions return numerical diagnostics without raising `NumericalError`.

## 4. Field coverage

Traversal order is fixed and determines the first reported fault. **Both** means pre-step and post-step. Each named composite field is traversed recursively through vectors, matrices, tuples, arrays, sequences and active object-variant branches. Ignore integers, enums, booleans, strings, pointers, callbacks and distinct handles.

| # | Collection | Both | Pre only | Post only |
|---|---|---|---|---|
| 1 | `cfg`, `sleepCfg` | — | `gravity`, `contactHertz`, `contactDampingRatio`, `maxPenetrationBias`, `restitutionThreshold`, `hitEventThreshold`, `speculativeMargin`; `sleepCfg.maxMovement`, `sleepCfg.timeBeforeSleep` | — |
| 2 | every dense body, including static, kinematic, sleeping and sensors | `arena.sims`: `pos`, `rot`; `arena.states`: `linVel`, `angVel`; `arena.sims`: `force`, `torque` | `arena.states.invMass`; `arena.sims`: `invMass`, `invInertiaBody`, `friction`, `restitution`, `linDamping`, `angDamping`, `gravityScale`, `shape` | — |
| 3 | `joints` with `alive and not broken` | — | `def` | — |
| 4 | registered static geometry, only when dirty or counts changed | — | §5 | — |
| 5 | `articulations` with `alive` | `basePos`, `baseRot`, `baseVel`, `q`, `dq` | `tau`, `fExt`, `links` | — |
| 6 | `granularSystems` | `pos`, `vel`, `omega`, then granular cell bound below | `cfg`, `materials`, `planes`, `radius`, `mass`, `inertia` | — |
| 7 | `mpmSystems[].core` | `particles`, `particleTau` | `cfg`, `materials`, `invH` | — |
| 8 | `eulerianFluids` | `u`, `v`, `w`, `density`, `temperature` | `cfg`, `userSolidVel` | — |
| 9 | `cosseratRods` | `core.pos`, `core.vel`, `core.rot`, `core.angVel` | `core.prevPos`, `core.prevRot`, `core.extForce`, `core.extTorque`; wrapper `attachments` | — |
| 10 | `emSystem`, if any dipole, conductor, sheet, loop, segment or particle exists | `uniformB`, `uniformE`; each particle `pos`, `vel` | `cfg`; each particle `qOverM`; each dipole `momentLocal`, `softening`; `conductors`, `sheets`, `loops`, `segments` | — |
| 11 | `aeroSystem`, if attachments exist | `time`; active attachments: `wagY1`, `wagY2`, `omega`, `lastVi`, `lastThrust`, `lastTorque` | `rho`, `groundY`; active attachments: `span`, `chord`, `incidence`, `dihedral`, `controlDeflection`, `polar`, `tailArm`, `tailArea`, `tailIncidence`, `tailSlope`, `rotor`, `hubOffset`, `shaftAxis`, `radius` | — |
| 12 | `vehicleSystem` | each vehicle `states` | each vehicle `wheelbase`, `wheels`, `axles`, `controls`; system `soils` if vehicles exist | — |
| 13 | `orbitalSystem`, if centrals, spacecraft or n-body bodies exist | `spacecraft`, `time` | `centrals`, `nbodyG`, `nbodyEps`, `nbodyTheta` | `bhTree.nodes` |
| 14 | `marineSystem`, if bodies exist | each body `pronyStates` | each body `parts`, `addedMass`, `morison`, `pronyTerms`, `wakeTol`; then system `env`, `steep` | each body `lastSubmergedVol`, `lastBuoyancyForce`, `lastHydroTorque`, `lastRadiationForce` |
| 15 | `mooringSystem` | active lines: `pos`, `vel` | active lines: `extForce`, `lineType`; then system `env` once if any line is active | — |
| 16 | `propulsionSystem` | each propeller `rps` | each propeller `localPos`, `axis`, `diameter`, `wP0`, `tP`, `xPdash`, `curve`, `shaftTau`, `cmdRps`; then each rudder `coeffs`, `maxAngle`, `maxRate`, `cmdAngle`, `angle`; then `hulls` | each propeller `lastThrust`, `lastTorque`, `lastVa`, `lastUR`; each rudder `lastFN`, `lastUR`, `lastAlphaR` |
| 17 | `fractureSystem.bodies` with `active` | — | `desc` | — |

Within each element, check "both" fields first, then the phase-specific fields, in listed order. For a body, after the six shared fields, perform the pre-step zero-rotation check before the remaining pre-only fields. Check system-level fields of EM and aero before their elements.

Domain checks:
- Stored body rotation: if all four components are finite and zero, report pre-step `nfInvalidRotation`. Do not require exact unit length. Creation and rotation setters still accept the existing zero-quaternion default and store identity.
- Granular: for each non-empty system, `cell = 2*rMax + skin`, where `skin = cfg.skin` if `cfg.skin > 0`, otherwise `0.3*rMax` (`granular/dem.nim:278–279`). If `cell` is non-finite or ≤ 0, report `nfOutOfRange`, field `"rMax"`. Then require `abs(p / cell) < 1e9` on every axis, pre and post; failure is `nfOutOfRange`, field `"pos"`, with the grain index in `subIndex`. Report non-finite positions as `nfNonFinite` first. This matches `snapshot.nim:3304–3316`.
- Optional `maxMagnitude`: require `abs(x) <= maxMagnitude` only for body pos, linVel and angVel; articulation basePos, q and dq; granular pos and vel; rod pos and vel; mooring pos and vel; EM particle pos and vel. Check immediately after that field's finiteness check. Equality passes. Material constants, orbital μ and charge-to-mass values are not limited.
- Preserve finite negative conventions: mooring `dampingBA`, granular plane friction < 0, callback friction < 0, finite negative `dt`, and zero inverse mass on fixed bodies. Add no blanket sign checks.

Exclusions: granular `dtDem` (+Inf for an empty system), BVH nodes, contact caches, solver scratch, vehicle scratch arrays, articulation cached arrays other than `fExt`, MPM grid arrays, Eulerian pressure and scratch, and inactive or dead entries as listed above. Do not reflectively scan the entire world.

Telemetry decision (OQ-S67-3): **aero telemetry is fatal**, both pre and post. `lastVi`, `lastThrust` and `lastTorque` are serialized (`snapshot.nim:1384`) and hashed (`fields/aerodynamics.nim:279–281`). The orbital Barnes–Hut tree feeds forces; check it post-step only. The other telemetry listed above is also fatal post-step.

## 5. Atomic APIs and static geometry

All checks in this section run before any mutation. Under `npStrict` and `npSkipReported`, invalid API calls raise `NumericalError` with `npApi`. API faults never latch. If the world is already latched, preserve its latched diagnostic; otherwise store the API diagnostic. Valid repair calls remain allowed while latched.

| API in `dynamics/world.nim` | Check |
|---|---|
| `createBody` :424 | Every float in `BodyDef`, including `mass` and `rot`. For a dynamic body with `mass > 0`, compute `1/mass` and `computeBodyInvInertia(def.shape, def.mass)`; if `1/mass` is non-finite reject `nfOutOfRange` field `"mass"`; else if any inverse inertia is non-finite reject `nfOutOfRange` field `"shape"`. Finite zero or negative mass keeps existing behavior. |
| `createStaticTriMeshBody` :431, `createHeightFieldBody` :455, `createCompoundBody` :479 | Check all input arguments and the complete input definition **before** `arena.createBody`. For compounds, check `authoringPos`, `authoringRot`, the whole `built` value and all other scalar/vector arguments before computing the transformed pose; then check the computed `BodyDef`. |
| Convenience creators :621–725 and vehicle chassis :4968 | Inherit checks through `createBody`. |
| `applyForce` :579, both `applyImpulse` :585/:600, `applyTorque` :851, `applyAngularImpulse` :857 | Preserve the existing no-op for invalid handles and non-dynamic bodies. Then check arguments and compute resulting force, torque or velocities into locals. If a result is non-finite, reject with `nfOutOfRange` before waking. Only then wake and commit. |
| `setBodyPos` :788, `setBodyRot` :798, `setBodyTransform` :808, `setBodyLinVel` :820, `setBodyAngVel` :828 | Invalid handle still returns false. Otherwise reject non-finite arguments before mutation; check both `setBodyTransform` arguments before changing either. |
| `addJoint` :865, `setJointMotor` :919, `setJointServo` :938, `setJointLimits` :961, `setJointBreakThresholds` :989 | Preserve existing invalid-handle behavior. Check original floating-point arguments before resolving references or waking bodies. |

Low-level `BodyArena.createBody` remains unchanged. Other subsystem registration APIs retain their existing constructor validation; the next pre-step scan catches non-finite public state before advancing.

Fracture creates fragment bodies during a step at `world.nim:2998`. Split body creation into a private unchecked `createBodyCore`, used by public checked `createBody` and by fracture. At the fracture site, if validation is enabled and the fragment definition is invalid, still create the fragment through `createBodyCore`, but record `npPostStep`, `nsFragment`, index = new dense index, and the offending field. This is necessary because a NaN mass becomes inverse mass 0. Do not raise from inside fracture.

### Static geometry (OQ-S67-2)
- Register-time checks: `StaticTriMesh.verts`; `HeightField.cellSizeX`, `cellSizeZ`, `origin`, `heights`; each compound child `shape` and `localXf`. Do not scan derived BVH bounds.
- Compounds use the same registration rule; do not use the prototype's per-step compound scan.
- After directly editing public registered geometry, the caller must call `markStaticGeometryDirty`. The next positive step rescans all three collections before advancing. `revalidateStaticGeometry` scans immediately and **returns** a diagnostic without raising, under every policy; it marks geometry dirty on failure and clean on success. Revalidation does not clear a latched step fault.
- If the lengths of `staticMeshes`, `heightFields` or `compounds` differ from the validated counts, the next pre-step scan automatically rescans everything. A failed dirty scan keeps the world dirty. A successful registration updates its count only if the collection was previously clean.
- Diagnostic indices are collection indices; for compounds, `subIndex` = child index and field = `"children"`.
- This avoids the 0.11075 ms f64 terrain pre-scan measured in Note 266.

## 6. Defensive crash fixes

### 6.1 Box-box axis fallback
`src/nim_physics/collision/analytic.nim`: `collideBoxBox` starts at :267; `bestFaceAxis = -1` at :288; face selection :290–315; dereference at :363–365. Insert after line 315 and before line 318 (edge-edge axes), following `vault/prototypes/cycle265_defensive_fixes.patch`:
```nim
if bestFaceAxis < 0:
  recordBoxBoxFallback()
  return ContactManifold[T](normal: vec3(T(1), T(0), T(0)), count: 0)
```
If Nim's side-effect checking rejects the call, change `collideBoxBox` from `func` to `proc` without changing its signature.

Report a dropped contact even when all world state remains finite:
- `numerical_validation.nim` holds a thread-local pointer to the current world's event recorder, initially nil.
- The guarded step installs it on the calling thread and restores the previous value in `finally`. Workers `broadphaseTeamWorker` (:6874), `narrowTaskWorker` (:6926), `substepTeamWorker` (:7037), `islandTaskWorker` (:7105) and `restitutionTeamWorker` (:7168) do the same for their own world when validation is enabled.
- The fallback records a constant event: `npPostStep`, `nfDegenerateCollision`, `nsCollision`, index −1, field `"collideBoxBox"`. It is independent of scheduling.
- Direct collision calls outside a validated world step record nothing. The normal collision path does not read the thread-local sink. Legacy steps do not install the sink but still return the empty manifold.

### 6.2 Spatial hash
`cg/universal_spatial_hash3d_nim/src/spatial_hash3d_lib.nim`: `hashCell` :41–45; rebuild conversions :92–94; query span :131; query conversions :145–147; neighbor offset :152. Apply the spatial-hash part of `vault/prototypes/cycle265_defensive_fixes.patch`:
- `cellCoord[T: SomeFloat](c: T): int` computes `f = floor(c)`. If `f` is within the representable `int` range (64-bit: −2^63 ≤ f < 2^63; 32-bit: −2^31 ≤ f < 2^31), return `int(f)`. NaN returns 0. Other negative values return `low(int) div 2`; positive values return `high(int) div 2`.
- Hash multiplications and neighbor additions use unsigned wrapping arithmetic. Results are identical whenever the old signed operations did not overflow.
- For a query, let `spanF = ceil(queryRadius * invC)`. If `not (spanF >= 0 and spanF < 1000)`, enumerate all pairs `i < j` in lexicographic order and emit those with squared distance `<= queryRadius*queryRadius`. Keep the existing early return for fewer than 2 points or `queryRadius <= 0`.
- The widget cannot import another widget; keep this conversion local. Update the version comment in `src/nim_physics/soft/spatial_hash.nim:9`.

### 6.3 Additional conversion guard: Eulerian substeps
`src/nim_physics/fluid/eulerian_grid.nim:773` computes `clamp(int(ceil(dt / dtLim)), 1, f.cfg.maxSubsteps)`. Let `r = ceil(dt / dtLim)`. Use 1 if `r <= 1`; use `f.cfg.maxSubsteps` if `r >= T(f.cfg.maxSubsteps)` or `r` is NaN; otherwise use `clamp(int(r), 1, f.cfg.maxSubsteps)`. Every previously convertible value gives the same result.

## 7. Callbacks

- **Wind:** replace the four world consumption sites `world.nim:4670, 4712, 4736, 4767` with a private `evalWorldWind(w, ai, p)`. It calls the user's callback exactly once. If validation is enabled and any component is non-finite, record `npCallback`, `nfNonFinite`, `nsCallback`, index = attachment `ai`, field = `"wind"`, component = first bad axis, and use zero wind for that evaluation. Public `evalAeroWind` (`fields/aerodynamics.nim:224`) remains unchanged.
- **Friction:** serial site `world.nim:6663–6664` and parallel site :6950–6951. If validation is enabled and the result is non-finite, record `npCallback`, `nfNonFinite`, `nsCallback`, field = `"pairFrictionOverride"`, and pass −1 to `buildSolverContact` so the current step uses default friction. Finite negative returns remain the default-friction sentinel (`solver.nim:113–115`). Diagnostic: index = `ia`, subIndex = `ib`, handle = packed handle of `ia`, as passed to the callback.
- Record events only on failure. Use two atomic `uint64` keys in `NumericalState`: `callbackKey` and `collisionKey`; 0 means no event. On failure, keep the smallest nonzero key with a compare-and-swap loop.
  - Callback key: encode bits 60–63 as kind (1 wind, 2 friction), bits 32–59 as first index (28 bits), bits 4–31 as second index (28 bits), bits 0–3 as component (0 none, 1 x, 2 y, 3 z). For wind, first index = attachment and second = 0. For friction, use `ia` and `ib`. Wind therefore wins over friction; within one kind the lowest indices win.
  - Fragment fault: fracture runs on the calling thread in `finishStepPostSolve`; store the first fragment diagnostic directly in a private `fragment` field and reset it at the start of each step.
  - Collision key: set to 1 with an atomic store.
- Do not raise inside worker threads. Finish the current step, then report and latch.
- The standalone soft-coupling callbacks at `src/nim_physics/soft/coupling.nim:334–335, 383–384` are outside `PhysicsWorld` and remain unchanged in this slice. The wheel ray callback at `world.nim:4829` is internal engine code.

### Multiphysics coupler
`src/nim_physics/fluid/multiphysics_world.nim`: `stepMultiPhysicsImpl` starts at :7703 and calls `w.step(subDt)` at :7855. At its beginning, unless legacy, reject non-finite `dt` or `gravity` using the pre-step error rules, before mutating coupler, fluid or world. If the world is latched, return/raise the latched diagnostic there as well. Wrap the section from :7836 through :8633 in `try/finally` so `w.cfg.gravity = wSavedGrav` is restored even if a world step raises. A world fault stops the coupler at that substep; the coupler as a whole is not rolled back.

## 8. Snapshots and determinism

- Do not change the NPHY format, version, chunks or hash format. Exclude all `NumericalState` data from snapshots and from `worldStateHash` (:7329–7375).
- **Save:** add a local generic overload `proc putFloat[T: SomeFloat](w: var cgCodec.BinWriter; v: T)` to `snapshot.nim` before the writer helpers at :449. It sets a thread-local sticky flag when the value is non-finite, then calls `cgCodec.putFloat`. A Cycle 266 probe confirmed that Nim selects such a local overload for dot calls in both f32 and f64. Apply the same check to the direct `w.putF64(m.sleepTime)` at :720. In `encodeWorld` (:1475–1485), reset the flag before encoding. After encoding, if validation is enabled and the flag is set, return `seNonFiniteValue` before `copyBytesInto`, leaving the destination and existing checkpoint unchanged. Keep the existing unsupported-subsystem error first.
- Saving a latched world under enabled validation returns `seNonFiniteValue` if serialized data are non-finite, otherwise `seInconsistentState`. This applies to byte saves and checkpoints, including `allowPartial`.
- `npLegacyOff` retains old save behavior for an unlatched world.
- **Restore:** `restoreFromBytes` (:3728) remains the single path. Failed restore changes neither the world nor its validation state. Successful restore preserves the destination world's `NumericalConfig`. Then:
  - Set validated geometry counts to the restored collections' lengths. If the stream contains static geometry, clear the dirty flag; otherwise retain the destination's dirty flag.
  - If the destination was latched, run pre-step and post-step checks on the restored world. If it is still invalid (possible with partial snapshots, which omit Eulerian fluid), keep it latched with the new diagnostic. Otherwise clear the latch and last diagnostic.
  - If the destination was not latched, clear any previous non-latched diagnostic. If restored data pass the decoder but fail a world domain check, keep the existing successful restore result; the next step reports the pre-step fault.
- `loadWorldBytes` creates a fresh world with the default strict policy.
- Valid worlds produce byte-identical snapshots and identical hashes under all three policies and relative to `8c9f899`. Serial and 4-worker parallel runs produce identical hashes and diagnostics.

## 9. Overhead budget and implementation

Basis: Note 266 measured contact-scene scans at 0.07 % and 1000 free spheres at 6.71–14.81 % end-to-end.

| Scene (both precisions) | Frozen limit |
|---|---|
| `contacts256` | ≤ 5 % end-to-end |
| `spheres1000` | ≤ 15 % end-to-end, and isolated pre+post scan ≤ 30 ns per body; optimization target ≤ 10 % end-to-end |
| `gran64` | isolated pre+post scan ≤ 10 % of baseline step |
| `gran512`, `mpm216`, `mpm1728`, `euler16`, `ocean` | ≤ 5 % end-to-end |
| `terrain257` | isolated pre+post scan ≤ 0.020 ms total |
| `empty` | isolated pre+post scan ≤ 0.002 ms total |
| all | 0 added steady-state allocations over 20 measured valid steps |

Keep the overhead within budget by:
1. Using exponent-bit checks from the widget; never `classify` in the scan.
2. Writing one fused loop over bodies that reads each `BodySim` and `BodyState` by pointer and accumulates bad bits, locating the first field only if the accumulated value is nonzero.
3. Using block scans for flat `seq[T]` data and skipping empty subsystems with a single length check.
4. Validating static geometry at registration, not every step.
5. Leaving callback and collision atomics untouched on the success path; test optional limits once per scan.
6. Providing the runtime opt-out `setNumericalPolicy(w, npLegacyOff)`. Do not make opt-out the default or switch existing tests to it to hide failures.
7. Taking checkpoints only in the explicit rollback API.

## 10. Cartograph

Both `.cartograph/library` and `.cartograph/departments` were linked and readable; no relink was needed. Searched 58 current `widget.json` manifests (depth ≤ 3): `input validation` 0, `non-finite` 0, `isfinite` 0, `shard` 0, `checksum` 0; `finite` matched marine hydro and aerodynamics; `nan` matched binary codec and SNH-XPBD; `ieee` matched binary codec and fp-state-hash; `bounds` matched binary codec, rotational CCD and AABB. Source search found only type-specific helpers (rigid rotation, quaternions, PBF, curve validation, rotational CCD, steep waves). The only department is woodworking; not applicable. **No generic finite-check widget exists.**

### New widget: `universal-finite-check-nim` v1.0.0
Scope: pure, allocation-free IEEE-754 checks for `float32` and `float64` scalars and `openArray` data. No dependencies and no engine types. Other float sizes are a compile-time error.

```nim
func isFiniteBits*[T: SomeFloat](x: T): bool {.inline.}
  ## True for all finite values, including ±0 and subnormals.
func allFinite3*[T: SomeFloat](x, y, z: T): bool {.inline.}
func allFinite4*[T: SomeFloat](x, y, z, w: T): bool {.inline.}
func firstBad*[T: SomeFloat](xs: openArray[T]): int
  ## Zero-based offset of the first non-finite element; -1 if none or empty.
  ## Blocks of 8, as in vault/prototypes/cycle265_finite_check.nim.
func allFinite*[T: SomeFloat](xs: openArray[T]): bool {.inline.}
func withinBound*[T: SomeFloat](x: T; bound: T): bool {.inline.}
  ## x finite, bound finite, bound >= 0, abs(x) <= bound.
func firstOutside*[T: SomeFloat](xs: openArray[T]; bound: T): int
  ## First zero-based offset failing withinBound; -1 if none or empty.
```

- **Tests, both precisions:** ±0, ± smallest subnormal, ±1 and ± true maximum finite are finite; NaN, negative NaN bit pattern, +Inf and −Inf are not. For every array length 0..33, an all-finite array returns −1 and planting each non-finite value at every position returns that position; two planted values return the earlier one. Test an array whose low index is not zero. Bounds: equality passes; a larger value fails; bound 0 accepts ±0; invalid bounds −1, NaN and +Inf fail. 1,000 repeated scans allocate 0 times under `-d:nimAllocStats`.
- **Example** `examples/example_usage.nim`: scan `[0.0, 1.5, -2.0]` and print first bad index (−1); replace the middle element with NaN and print 1; print `withinBound` results.
- **Workflow:** `cartograph create --language nim --domain universal finite-check`; implement; `cartograph validate cg/universal_finite_check_nim`; `cartograph checkin --reason "Slice 67 generic finite checks" --no-publish cg/universal_finite_check_nim`; run `cartograph install universal-finite-check-nim` only if the widget is not already installed in `cg/`. For spatial hash, apply the patch locally, add the S67-3 direct-hash tests, validate, and run `cartograph checkin --bump minor --reason "Slice 67 safe conversion and hashing for out-of-range coordinates" --no-publish cg/universal_spatial_hash3d_nim`. Never edit `.cartograph/library`. No publish, deploy, release or merge.
- **Import** in `src/nim_physics/math/scalar.nim` and `src/nim_physics/numerical_validation.nim`:
```nim
from cg/universal_finite_check_nim/src/finite_check_lib as cgFinite import nil
```
  In `numerical_validation.nim`, define thin exported forwarding functions for the same public names; these are delegation only. Other `src/` modules use those wrappers.
- Migrate engine duplicates: `math/scalar.nim:9–11` and `granular/dem.nim:110–111` (keep existing names as forwarding wrappers), and update `math/vec3.nim:51` and `math/quat.nim:60` to use the scalar helper. Preserve low-level normalization behavior. Other widgets keep their internal helpers because widgets cannot import widgets.
- Reuse `universal-fp-state-hash-nim` through `worldStateHash` and `universal-binary-codec-nim` for decoding.

## 11. Existing tests

Searched all 70 `tests/test_*.nim` files plus `tests/slice66_eulerian_gates.nim` for NaN/Inf, defects, extreme magnitudes, time steps, geometry edits and widget counts.

Required amendments:
| File:line | Current assertion | Required change |
|---|---|---|
| `tests/test_slice39_packaging_and_dedup.nim:275` | Test name `all 53 cg/ widgets accounted for; 51 active src/ + 1 bench + 1 tools = 53 live-imported…` | Rename to 54 widgets, 52 active `src/`, 54 live-imported. |
| `tests/test_slice39_packaging_and_dedup.nim:284` | `check allWidgets.len == 53` | Change to 54. |
| `tests/test_slice39_packaging_and_dedup.nim:305` | `check activeSrc.len == 51` | Change to 52. |
| `tests/test_slice39_packaging_and_dedup.nim:307–372` | `ExpectedActiveSrc` ends with `universal_mac_grid_poisson3d_nim` | Append `"universal_finite_check_nim"`; retain every import check and `deferred.len == 0` at :381. |

Comment-only update:
- `tests/test_slice63_snapshot_wave3.nim:460–466`: update the comment to say the collider-free chains preserve the original snapshot fixture and that collidable chains now report a numerical fault. Keep the fixture and all assertions.

Preserve unchanged:
- `tests/test_slice8_parallel_and_stack_epa.nim:85–91, 99–106`: bodies created with default zero rotation.
- `tests/test_slice47_shadow_dedup_wave2.nim:136–142`: low-level quaternion normalization of NaN, Inf and zero; :426–427 low-level gyro input.
- `tests/test_slice47_shadow_dedup_wave2.nim:35–48`: spatial-hash aliased import hygiene.
- `tests/test_slice47_shadow_dedup_wave2.nim:561–623` and `tests/test_soft_and_fields.nim:411`: finite spatial-hash queries.
- `tests/test_collision.nim:381, 412, 420`: finite box-box contacts.
- `tests/test_slice56_mooring_cables.nim:592`, `tests/test_slice57_snapshot_subsystems.nim:131`: negative mooring damping.
- `tests/test_slice44_electromagnetics3d.nim:398–401`: large charge-to-mass ratio and small `dt`.
- `tests/test_slice64_granular_dem.nim:371–373`, `tests/test_slice60_steep_waves.nim:500–503`, `tests/test_slice62_stream_function_waves.nim:665–666`: existing constructor rejections.
- Snapshot rejection tests: `tests/test_slice53_snapshot_rollback.nim:417–432`, `tests/test_slice61_snapshot_wave2.nim:560, 629, 673`, `tests/test_slice62_stream_function_waves.nim:530`, `tests/test_slice63_snapshot_wave3.nim:558–561`, `tests/test_slice65_snapshot_wave4.nim:585–605`.

No existing test explicitly expects a world step or snapshot save to accept non-finite data. The full suite has not yet been run against this implementation. If another existing test fails in Cycle 267:
- If it describes a valid finite scenario that the new checks reject, fix the implementation; do not relax the test.
- If it intentionally exercises legacy corruption, retain its original assertions by running that specific subcase under `npLegacyOff`, and add an assertion that the default policy reports the exact diagnostic. Record each such change in the build note.
- Never change golden hashes for valid scenes.

## 12. New tests and gates

Files:
- `tests/slice67_nonfinite_fixtures.nim`: fixtures adapted from `vault/prototypes/cycle265_fixtures.nim` and the cases in `cycle265_subsystems_probe.nim`. Tests must not import from `vault/`.
- `tests/slice67_nonfinite_gates.nim`: shared gate bodies.
- `tests/test_slice67_nonfinite_validation.nim`: S67-1, 2, 3, 5, 6, 7, 8, 9, 10; f64 and f32.
- `tests/test_slice67_nonfinite_sweep64.nim` and `tests/test_slice67_nonfinite_sweep32.nim`: S67-4, one precision each.
- Matching `.nims` files with optimization speed and `nimAllocStats`, keeping runtime checks, as in Slice 66.
- Add one `tests/expected_ok.tsv` row per new test file after the first green run.

Use true maximum finite values: `1.7976931348623157e308` and `3.4028234663852886e38`; never `high(float64)` or `high(float32)`. Every gate runs in both precisions. Tests use an independent `classify` check to decide whether observed state is finite.

| Gate | Procedure | Pass criterion |
|---|---|---|
| **S67-1 End-to-end pre-step rejection** | For every direct state or `dt` case among the 30 Cycle 264 cases, and every direct-write case among the 39 Note 266 cases, inject NaN, +Inf and −Inf separately on fresh worlds. Run `step`, `stepParallel`, `tryStep` and `tryStepParallel`. | 100 % report `npPreStep` with the expected subsystem, index and field; strict calls raise `NumericalError`; try calls return an equal diagnostic. Exactly 0 callbacks. Compare a bitwise capture of all body, force, subsystem and event data before and after rejection, including non-finite bit patterns; also restore the injected value to its saved original and require the serialized bytes and `worldStateHash` to equal those of a control world. |
| **S67-2 Retry and time-step sentinels** | Restore each rejected field and run 21 steps; compare with a control. Call both step functions with dt = +0, −0 and −1. | 21/21 steps succeed and every hash equals the control. Finite non-positive dt: 0 state changes and ok. |
| **S67-3 Original defects and fallbacks** | Non-finite articulation `fExt`, `tau`, `q`; huge finite articulation forces; granular radius 1e20 and 1e30. Direct `collideBoxBox` with NaN translation. Collidable chains of 16, 32 and 64 links from `cycle265_chain_probe.nim`, up to 60 steps. | Articulation non-finite inputs: 9/9 pre-step `nsArticulation` diagnostics. Huge finite cases either remain finite or latch a fault; 0 defects. Direct NaN box pair: `count == 0`. Two dynamic overlapping boxes with half-size 1e31 in a world: latched diagnostic on the first step. Each chain latches a diagnostic within 60 steps (Note 266: steps 17–38), with 0 `IndexDefect`. Direct spatial hash with NaN, ±Inf, ±1e15, ±1e20, ±1e30 coordinates returns without defect. Finite 2,000 box pairs and 501-point hash query match golden hashes recorded from baseline. |
| **S67-4 Adversarial sweep** | Defined below. | 0 defects, signals or timeouts; 100 % of non-finite injections report a diagnostic; every successful step leaves all covered fields finite; serial and parallel diagnostics and successful hashes are identical. |
| **S67-5 Post-step fault and recovery** | Free body in zero gravity; set position.x and linVel.x to the true maximum finite value, `dt = 1`. Separate aero cases: ω and ρ = maximum finite. | First step latches `npPostStep`; body case reports `nsBody`, field `pos`. Each of the next 3 steps returns the same diagnostic, with 0 callbacks and unchanged state. Clearing before repair returns a fault. Restoring a checkpoint clears the fault; 10 replayed steps at 1/60 s match control bit for bit. Manual repair followed by clear allows the next step. Rollback API restores identical bytes and hash with `nrRestored`; Eulerian rollback returns `nfRollbackUnavailable` and does not advance. |
| **S67-6 Atomic APIs** | For every API row in §5, inject NaN, +Inf and −Inf into each argument family; use sleeping bodies for force tests. Also add maximum finite force to an existing maximum finite force. | Every invalid call raises an `npApi` `NumericalError`; body count, geometry counts, overlap-query results, sleep flags, velocities and serialized bytes are unchanged. A valid call immediately afterward succeeds. Zero-quaternion creation stores identity. |
| **S67-7 Callbacks and parallel determinism** | Wind on lifting surface, rotor and sphere; friction serial and on the 513-body parallel scene with 4 workers. Return NaN, +Inf, −Inf; in fresh worlds return finite −1 and +0.5. Plant multiple bad friction callbacks. | Every non-finite callback: latched `npCallback` with correct field and index. Finite −1 and +0.5: success, with serial = parallel and strict = legacy hashes. Multiple friction faults: identical diagnostic across serial, parallel and 3 repeated runs. The parallel control executes ≥ 1 callback on a worker thread. |
| **S67-8 Static geometry registration** | Register mesh, height field and compound with NaN, +Inf, −Inf; then register valid ones, edit one value directly, call `markStaticGeometryDirty` and step. Append invalid geometry directly to each public collection. | 9/9 invalid registrations raise `npApi` and leave counts unchanged. 6/6 later edits/appends are rejected before advancing. After repair and revalidation, the next step succeeds. |
| **S67-9 Compatibility, snapshots and determinism** | Rerun the 20 finite scenes of Note 266 for 12 steps; add checks for empty granular system, mooring damping −0.05, EM charge-to-mass 1.75882001076e11, granular Young's modulus 2.1e11, and the 3 orbital scales. Save/restore valid and faulted worlds. | All valid scene hashes and snapshot bytes equal golden values captured from `8c9f899`, for all 3 policies, serial and parallel. Saving a non-finite world returns `seNonFiniteValue` and leaves destination bytes and previous checkpoint unchanged. Failed restore preserves fault and diagnostic. Successful restore preserves policy. Changing policy alone changes neither hash nor snapshot bytes. Planted control: changing one finite position by 1 changes the hash. |
| **S67-10 Allocations** | After 10 warm-up steps, measure 20 valid steps on empty, 1000-sphere, 256-contact, MPM 216 and 8³ Eulerian scenes, plus 100 direct pre/post scans. | Direct scans: 0 allocations. Each listed scene: 0 allocations, equal to the same scene under `npLegacyOff`. |
| **S67-11 Packaging and widget hygiene** | Run `nimble verify_pkg`, extending its external consumer to import the new API and catch one `NumericalError`; validate both widgets. | `nimble install` succeeds in all 3 modes; consumer prints `VERIFY_PKG_CONSUMER_OK`; both widgets validate; migrated engine helpers delegate to `cg/`. |
| **S67-12 Performance** | Run the benchmark in §13 in release mode, outside unit tests. | All §9 limits hold in both precisions. Use 10 warm-up steps and median of 9 alternating rounds; repeat steps within each round to reach at least 20 ms where practical (Eulerian: 1 step per round). Compare against a baseline binary built from `8c9f899`. If a timing limit fails, take up to 2 more independent measurements; pass only if at least 2 measurements pass. Record all measurements. |

### S67-4 exact sweep
Targets (19): config `gravity`; body `pos`; body `linVel`; body `rot`; joint `restLength`; articulation `fExt`; granular `vel`; granular `radius`; MPM `pos`; Eulerian `u`; rod `pos`; EM particle `vel`; aero `incidence`; vehicle `throttle`; orbital `mu`; marine `waterY`; mooring `current`; propulsion `rps`; fracture `impulseThreshold`.

- Values (14): NaN, +Inf, −Inf, +0, −0, smallest positive subnormal, +1e6, −1e6, +1e20, −1e20, +1e30, −1e30, +max finite, −max finite.
- **19 × 14 = 266 cases per precision**, up to 5 steps each. A seeded generator (seed `0x6700266`) chooses the axis for vector targets and the solve order from `soCanonical`, `soColoredScalar`, `soColoredSimd`; even case indices enable sleeping, odd ones disable it. Run every case serially and run the rigid, joint, articulation and granular cases also with a 4-worker pool.
- Add a rigid scale matrix: length scales 1e-6, 1 and 1e6; for each scale, 3 axes × 3 fields (pos, linVel, angVel) × 3 non-finite values = **81 rejection cases**, plus 3 valid control worlds × 10 steps. All 3 controls must complete 10/10 steps.
- For parallel cases, set `minParallelPairs`, `minParallelBroadphaseLeaves` and `minParallelIslands` to 1 on the small scenes; S67-7 separately proves worker dispatch.
- Add 2 `dt` cases per precision: on the 513-body scene with `maxDt = 1`, `dt = 1e20` is rejected before any callback; on a 2-body scene with default config, `dt = 1e30` either succeeds with finite state or reports a diagnostic within 5 s.
- Isolate each serial and parallel case in a Linux child process with a 5 s alarm per case; create each case's world and worker pool inside the child. On non-Linux platforms run inline. Do not skip cases.

Runtime: each new test file must finish in **≤ 120 s** including compilation under the parallel runner; target ≤ 60 s. If needed, split the core file by precision. Do not add large terrain or large Eulerian benchmarks to unit tests.

## 13. Benchmark and example updates

- Add `benchmarks/bench_numerical_validation.nim`, separate so existing benchmark hashes stay unchanged. Port the scenes from `vault/prototypes/cycle265_bench.nim`. Output per precision and scene: pre/post scan time, step time, overhead, ns per body and allocations. Support `--write-baseline=<file>` and `--compare=<file>` using a simple TSV; compile the same benchmark against baseline sources with `-d:slice67Baseline`, which compiles out calls to new APIs. Default comparison is strict versus legacy in the same binary.
- Add `nimble bench_validation`, compiling that benchmark with `-d:release --mm:arc` for f64 and f32.
- Add `examples/numerical_validation.nim`: create a falling box, save a checkpoint, attempt a NaN force and catch `NumericalError`, inject NaN directly into velocity, show the `tryStep` diagnostic, repair it, then cause an overflow and restore the checkpoint. Print diagnostics and final position; exit nonzero if any expected outcome differs. Runtime ≤ 5 s.
- Add a short `README.md` section describing default validation, `tryStep`, recovery and `npLegacyOff`. Existing benchmarks continue under default validation with unchanged hashes.

## 14. Build checklist for Cycle 267

1. Put `/home/box/.nimble/bin` on PATH; confirm `main` and record the starting commit. Confirm Cartograph links; run `cartograph link` only if missing.
2. Before changing engine code, build baseline `8c9f899` and capture golden hashes and baseline timings for the 20 finite scenes, direct box pairs and spatial-hash query in f64 and f32.
3. Create, test, validate and check in `universal-finite-check-nim` v1.0.0; patch, test and check in `universal-spatial-hash3d-nim` v1.2.0 through Cartograph.
4. Apply box-box, collision reporting and Eulerian conversion changes; migrate engine scalar helpers.
5. Add `numerical_validation.nim`, world state, configuration API and field scans; wrap serial and parallel steps.
6. Add atomic body, force, setter and joint checks, fracture handling and static-geometry revalidation.
7. Add wind and friction callback checks and multiphysics gravity restoration.
8. Add snapshot save checks, restore behavior and rollback API.
9. Write new tests and run S67-1..10 in both precisions; also build S67-3 in debug mode.
10. Amend the packaging test; add benchmark, example, nimble task, README section and expected-count rows.
11. Run full parallel `nimble test`; resolve failures according to §11. Run S67-12, the new example, and `nimble verify_pkg`.
12. Write build note 268, update vault indexes and cycle state, and commit locally. Do not push from the build wake.

**Fallback if time is short:** do not drop any gate, disable default validation, or reduce field coverage. Only README polish may be deferred.

## 15. Open questions after freeze

- OQ-S67-1: closed for Slice 67 by the confirmatory probe and opt-in `maxDt`.
- OQ-S67-2: closed by explicit dirty marking and count tracking.
- OQ-S67-3: closed; specified telemetry and orbital tree data are fatal.
- OQ-S67-4: remains a performance target; hard limit 15 %, target 10 %.
- OQ-S67-5: remains open; profile granular checkpoint restore separately.
