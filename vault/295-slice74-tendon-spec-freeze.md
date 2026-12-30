# Note 295 — Slice 74 spec freeze: 3D tendons, pulleys, winches and muscles

**SPEC FROZEN. Cycle 294 (Slot 2 — Build Slice 74, Even Creative Physics Track).** Build at Cycle 295 (Slot 3). Baseline: `7a953ab`. Follows Notes 293 and 294. Where these differ, this note wins. Line numbers below refer to the baseline; locate edited code by procedure name.

This note resolves OQ-S74-6 through OQ-S74-10 and adopts the Cycle 293 decisions for OQ-S74-1..5. Numerical tolerances in this note are acceptance criteria chosen for the build, unless explicitly labeled as measured.

## 1. Scope and resolved decisions

- v1 supports opt-in, massless, frictionless transmissions between **maximal rigid bodies**: static, kinematic and dynamic bodies, including compound and Slice 72 variable-mass bodies. Tendons pass through sliding via-points with isolated sphere or infinite-cylinder wraps, use weighted spatial branches, or are fixed linear combinations of hinge and prismatic joints.
- **OQ-S74-6:** API, limits and diagnostics are frozen in §§2–3; gates and sharding in §11. Capstan friction remains deferred.
- **OQ-S74-7:** no mandatory external engine cross-check and no experimental muscle dataset. Checked this wake: neither `mujoco` nor `opensim` is importable in the current Python environment. Closed-form benchmarks are sufficient. The muscle remains a control/animation model and must not be described as experimentally validated.
- **OQ-S74-8:** no post-restitution tendon correction in v1. End-of-frame contact restitution stays unchanged; the next substep restores the tendon constraint. S74-9 measures the residual.
- **OQ-S74-9:** sleeping, side-site connectivity and non-dynamic tendons follow §6 identically in all kernels.
- **OQ-S74-10:** an elastic tendon's optional hard maximum moves by the same amount as its rest length (§8). Existing prismatic motor and limit code remains unchanged in Slice 74, preserving existing joint reference hashes; only the new fixed-tendon Jacobian uses the exact prismatic derivative.

## 2. Public Nim API

Types and constructors live in `src/nim_physics/dynamics/tendon.nim`; world procedures live in the included `src/nim_physics/dynamics/world_tendon.nim`. Export both through `nim_physics`. All scalars use `T: SomeFloat`, instantiated for `float32` and `float64`. Units are SI. Local coordinates are relative to the body's current origin (center of mass), as with joint anchors.

```nim
type
  TendonHandle* = object
    index*, gen*: uint32

  TendonError* = object of ValueError

  TendonSite*[T: SomeFloat] = object
    body*: BodyHandle
    fixedToWorld*: bool
    local*: Vec3[T]

  TendonElementKind* = enum
    teSite, teSphere, teCylinder

  TendonElement*[T: SomeFloat] = object
    kind*: TendonElementKind
    site*: TendonSite[T]
    body*: BodyHandle
    obstacleFixed*: bool
    localCenter*, localAxis*: Vec3[T]
    radius*: T
    hasSide*: bool
    side*: TendonSite[T]

  TendonBranch*[T: SomeFloat] = object
    elements*: seq[TendonElement[T]]
    weight*: T

  TendonJointTerm*[T: SomeFloat] = object
    joint*: JointHandle
    coef*: T

  TendonLaw* = enum
    tlElastic, tlHard, tlBilateralElastic

  TendonDrive* = enum
    tdNone, tdWinch, tdMuscle

  TendonWinchMode* = enum
    twRate, twTarget

  TendonDef*[T: SomeFloat] = object
    branches*: seq[TendonBranch[T]]
    jointTerms*: seq[TendonJointTerm[T]]
    offset*: T
    law*: TendonLaw
    restLength*, stiffness*, damping*: T
    enableHardLimit*: bool
    maxLength*: T
    drive*: TendonDrive
    winchMaxForce*, winchMaxRate*, minRestLength*, maxRestLength*: T
    muscleMaxForce*, optimalLength*, tendonSlackLength*, maxShorteningVel*: T
    eccentricRatio*, activationTime*, deactivationTime*, initialActivation*: T
    breakForce*: T

  TendonWrapInfo*[T: SomeFloat] = object
    branch*, element*: int
    wrapped*, fallback*, oppositeSide*: bool
    arcAngle*: T

  TendonJacobianEntry*[T: SomeFloat] = object
    body*: BodyHandle
    linear*, angular*: Vec3[T]

  TendonInfo*[T: SomeFloat] = object
    valid*, geometryValid*: bool
    length*, lengthRate*, restLength*, maxLength*: T
    elasticTension*, hardTension*, muscleTension*, tension*, meanTension*: T
    elasticImpulse*, hardImpulse*, muscleImpulse*: T
    activation*, excitation*: T
    winchMode*: TendonWinchMode
    winchRate*, winchTarget*: T
    winchStalled*, slack*, broken*, sleeping*: bool
    elasticEnergy*, winchWork*, muscleWork*: T
    wraps*: seq[TendonWrapInfo[T]]
    routeSwitches*: uint32

  TendonBreakEvent*[T: SomeFloat] = object
    tendon*: TendonHandle
    substep*: int
    tension*: T

const InvalidTendonHandle* = TendonHandle(index: high(uint32), gen: 0'u32)

func `==`*(a, b: TendonHandle): bool {.borrow.}

func tendonSite*[T: SomeFloat](body: BodyHandle; local: Vec3[T]): TendonSite[T]
func tendonWorldSite*[T: SomeFloat](position: Vec3[T]): TendonSite[T]
func tendonPoint*[T: SomeFloat](site: TendonSite[T]): TendonElement[T]
func tendonSphere*[T: SomeFloat](body: BodyHandle; center: Vec3[T]; radius: T): TendonElement[T]
func tendonCylinder*[T: SomeFloat](body: BodyHandle; center, axis: Vec3[T]; radius: T): TendonElement[T]
func tendonWorldSphere*[T: SomeFloat](center: Vec3[T]; radius: T): TendonElement[T]
func tendonWorldCylinder*[T: SomeFloat](center, axis: Vec3[T]; radius: T): TendonElement[T]
func withTendonSide*[T: SomeFloat](obstacle: TendonElement[T]; side: TendonSite[T]): TendonElement[T]
func tendonBranch*[T: SomeFloat](elements: openArray[TendonElement[T]]; weight: T = T(1)): TendonBranch[T]
func defaultTendonDef*[T: SomeFloat](): TendonDef[T]
func tendonJointTerm*(joint: JointHandle; coef: float64): TendonJointTerm[float64]

proc addTendon*[T: SomeFloat](w: var PhysicsWorld[T]; def: TendonDef[T]): TendonHandle
proc removeTendon*[T: SomeFloat](w: var PhysicsWorld[T]; h: TendonHandle): bool
proc cutTendon*[T: SomeFloat](w: var PhysicsWorld[T]; h: TendonHandle): bool
proc setTendonWinch*[T: SomeFloat](w: var PhysicsWorld[T]; h: TendonHandle; rate: T): bool
proc setTendonWinchTarget*[T: SomeFloat](w: var PhysicsWorld[T]; h: TendonHandle; target: T): bool
proc setTendonExcitation*[T: SomeFloat](w: var PhysicsWorld[T]; h: TendonHandle; excitation: T): bool
proc setTendonRestLength*[T: SomeFloat](w: var PhysicsWorld[T]; h: TendonHandle; restLength: T): bool
proc setTendonMaterial*[T: SomeFloat](w: var PhysicsWorld[T]; h: TendonHandle; stiffness, damping: T): bool

func isTendonAlive*[T: SomeFloat](w: PhysicsWorld[T]; h: TendonHandle): bool
func tendonCount*[T: SomeFloat](w: PhysicsWorld[T]): int
func tendonHandles*[T: SomeFloat](w: PhysicsWorld[T]): seq[TendonHandle]
func tendonInfo*[T: SomeFloat](w: PhysicsWorld[T]; h: TendonHandle): TendonInfo[T]
func tendonDef*[T: SomeFloat](w: PhysicsWorld[T]; h: TendonHandle): TendonDef[T]
func tendonPath*[T: SomeFloat](w: PhysicsWorld[T]; h: TendonHandle): seq[Vec3[T]]
func tendonBranchPath*[T: SomeFloat](w: PhysicsWorld[T]; h: TendonHandle; branch: int): seq[Vec3[T]]
proc tendonPathInto*[T: SomeFloat](w: PhysicsWorld[T]; h: TendonHandle; output: var seq[Vec3[T]])
func tendonJacobian*[T: SomeFloat](w: PhysicsWorld[T]; h: TendonHandle): seq[TendonJacobianEntry[T]]
func brokenTendons*[T: SomeFloat](w: PhysicsWorld[T]): lent seq[TendonHandle]
func tendonBreakEvents*[T: SomeFloat](w: PhysicsWorld[T]): lent seq[TendonBreakEvent[T]]

```

The declaration block above was checked by compiling a stub against `nim_physics`. The object fields are input/output values; callers do not need arena access. `PhysicsWorld` stores tendon state in a non-exported field `tendonSystem: TendonSystem[T]`.

### 2.1 Constructors and defaults

- `tendonSite` and body obstacle constructors copy the supplied handle. World constructors set `fixedToWorld`/`obstacleFixed = true` and store `InvalidBodyHandle`. For world-fixed entries, `local`/`localCenter`/`localAxis` are world coordinates. Normalize unused fields of world-fixed entries when storing.
- `tendonPoint`, `tendonBranch` (default weight 1) and `withTendonSide` build paths. Constructors do not validate world state; `addTendon` does.
- `defaultTendonDef[T]()` returns empty `branches` and `jointTerms`, `offset = 0`, `law = tlElastic`, `restLength = 1`, `stiffness = 100`, `damping = 0`, `enableHardLimit = false`, `maxLength = 1`, `drive = tdNone`, `winchMaxForce = 0`, `winchMaxRate = 1`, `minRestLength = 0`, `maxRestLength = 1000`, `muscleMaxForce = 100`, `optimalLength = 1`, `tendonSlackLength = 0`, `maxShorteningVel = 2`, `eccentricRatio = 1.4`, `activationTime = 0.01`, `deactivationTime = 0.04`, `initialActivation = 0`, `breakForce = 0`. Users set `restLength` explicitly for their scene; there is no implicit inference.
- A drive starts stopped: winch mode `twRate`, rate 0; muscle excitation equals `initialActivation`.

### 2.2 Validation and limits

| Limit | Frozen value |
|---|---|
| Tendon slots per world, including removed slots retained for generations | 65,536 |
| Spatial branches per tendon | 1–8 |
| Elements per spatial branch | 2–32 |
| Total spatial elements per tendon | ≤ 128 |
| Fixed joint terms per tendon | 1–16 |

Exactly one of `branches` and `jointTerms` is nonempty. Each branch starts and ends with `teSite`; adjacent obstacles are rejected. Spatial `offset` must be 0. Fixed tendons may use an offset within the magnitude bound and refer only to live, unbroken `jkHinge` or `jkPrismatic` joints. Duplicate joints in one fixed tendon are rejected; combine their coefficients before adding. Fixed coefficients are signed, `|coef| ≤ 1e4`, with at least one nonzero. Spatial weights satisfy `1e-4 ≤ weight ≤ 1e4`.

Every numeric field must be finite. Every coordinate, length and offset has magnitude ≤ `1e6`. Radius is within `[1e-4, 1e6]`; cylinder axis length must be between `1e-6` and `1e6`, and the axis is normalized on insertion. All referenced handles must be alive. Spatial rest length is ≥ 0; fixed rest length may be negative.

- `tlElastic`: `0 ≤ stiffness ≤ 1e9`, `0 ≤ damping ≤ 1e9`. Both may be zero (inactive passive row, useful with a muscle).
- `tlHard`: `restLength` is the hard maximum. Require `stiffness = 0`, `damping = 0`, and `enableHardLimit = false`.
- `tlBilateralElastic`: fixed tendons only; same stiffness/damping ranges as elastic; no optional hard limit.
- Optional hard limit: elastic only; `maxLength ≥ restLength`.
- Winch: `0 ≤ winchMaxForce ≤ 1e9` (0 = unlimited), `1e-6 ≤ winchMaxRate ≤ 1e4`, `minRestLength ≤ restLength ≤ maxRestLength`, both limits within the magnitude bound; spatial minimum ≥ 0.
- Muscle: `0 ≤ muscleMaxForce ≤ 1e9`, `1e-4 ≤ optimalLength ≤ 1e6`, `1e-4 ≤ maxShorteningVel ≤ 1e6`, `1 ≤ eccentricRatio ≤ 3`, activation and deactivation times in `[1e-4, 1e4]`, initial activation in `[0,1]`.
- `0 ≤ breakForce ≤ 1e9`; 0 disables rupture.
- At insertion, every wrapped segment's adjacent endpoints and any side site must lie **strictly outside** the sphere or infinite cylinder.

`addTendon` validates the entire definition before mutating anything and raises `TendonError` on invalid input.

### 2.3 Handles, mutation and queries

- Stable slots: reuse the lowest dead slot, otherwise append. A new slot has generation 1. On removal, increment that slot's generation immediately (wrap `high(uint32)` to 1), so an old handle becomes stale before reuse. Never swap-remove tendon slots.
- `removeTendon` returns false for an invalid or stale handle. Successful removal wakes surviving participants. A ruptured tendon remains a live, inspectable handle with `broken = true` until removed; it exerts no force and creates no island edges.
- `cutTendon` manually marks an intact tendon broken, zeros its impulses and wakes participants. It emits no force-rupture event. Returns false if stale or already broken.
- Every setter returns false without mutation for a stale handle, broken tendon, incompatible drive/law, non-finite value or invalid value. A successful setter wakes participants if and only if the stored command or value changes.
- `setTendonRestLength` changes rest length instantly, respecting winch bounds if driven by a winch, shifts an optional hard limit by the same delta, and discards warm impulses. It adds no winch work.
- `setTendonMaterial` is valid for elastic and bilateral elastic laws and discards warm impulses.
- `tendonInfo` for a stale handle returns `valid = false`; other stale queries return empty/default values.
- `tendonDef` returns an independent copy of the current stored definition, including CoM-adjusted local coordinates and current rest length.
- Queries between steps use committed `sims.pos/rot`. They evaluate geometry with a copy of stored history and never mutate state. If current geometry is invalid, `tendonInfo` returns `geometryValid = false` with stored actuator and force data; path and Jacobian queries return empty sequences.
- `length` and `lengthRate` are current values. Tension components are the **final relaxed impulse of the last simulated substep divided by that substep's h**, in newtons (or the generalized force conjugate to a fixed tendon's length). `tension` is their signed sum. `meanTension` is the sum over the last frame of final substep total impulses, divided by frame dt. Never sum impulses across iterations.
- `slack = true` when an intact tendon has total tension exactly zero; it is a reporting flag.
- `tendonHandles` returns live handles in ascending slot order. `tendonJacobian` returns entries merged per body and sorted by body handle index.
- `tendonPath` returns branches concatenated in order. Each wrapped arc uses 8 equal segments, including both tangent endpoints. Fixed tendons return an empty path. Use `tendonBranchPath`, defined below, to retrieve an individual branch.
- `tendonPathInto` clears logical length and reuses capacity; it does not allocate if the caller reserved enough capacity. The maximum returned path has at most 128 sites + 9×128 arc points; callers can reserve 1,280 points.
- Tendons do not disable collisions between connected bodies. Use existing collision filters or joints where needed.

Additional public query: `func tendonBranchPath*[T: SomeFloat](w: PhysicsWorld[T]; h: TendonHandle; branch: int): seq[Vec3[T]]`. It returns one branch, or an empty sequence for a stale handle, invalid branch or fixed tendon.

## 3. Files and module layout

| File | Responsibility |
|---|---|
| `cg/universal_tendon3d_nim/src/tendon3d_lib.nim` (new widget 1.0.0), plus manifest, tests and example | Pure generic kernels: straight and wrapped segments, side selection, merged wrench accumulation, projected elastic/hard/muscle impulses, activation. Cartograph widgets must be self-contained; this widget must not import other widgets. |
| `src/nim_physics/dynamics/tendon.nim` | Public types, constructors, validation, storage types, CoM re-reference helper, conversions between engine vectors and widget arrays. Does not import `world.nim`. |
| `src/nim_physics/dynamics/world_tendon.nim` | Included into `world.nim` immediately after `include ./world_variable_mass`. World API, lifecycle, preparation, solver passes, events and hashing. |
| `src/nim_physics/dynamics/world.nim` | Storage, import/export of `tendon`, forward declarations, islands, three kernels, waking, sleeping and faults. |
| `src/nim_physics/dynamics/world_variable_mass.nim` | Call the `tendon.nim` CoM helper from `vmShiftBody`. |
| `src/nim_physics/dynamics/snapshot.nim`, `src/nim_physics/numerical_validation.nim`, `src/nim_physics.nim` | TEND chunk, diagnostic subsystem and public exports. |
| `tests/slice74_common.nim` | Shared fixtures and failure collection; not a test executable. |
| `tests/test_slice74_mechanics.nim`, `tests/test_slice74_mechanics32.nim` | S74-1..5, f64 and f32 respectively. |
| `tests/test_slice74_dynamics.nim`, `tests/test_slice74_dynamics32.nim` | S74-6..10, f64 and f32 respectively. |
| `tests/test_slice74_runtime.nim`, `tests/test_slice74_runtime32.nim` | S74-11..15, f64 and f32 respectively. |
| `tests/test_slice74_packaging.nim` | S74-16 functional checks, both precisions. |
| `examples/tendon_crane.nim` | Winch crane demo. |
| `benchmarks/bench_suite.nim` | Register scene `tendon_world`. |

Each test executable gets a sibling `.nims` containing `switch("opt", "speed")`, as in Slice 72. `nimble test` discovers `tests/test_*.nim`; update `tests/time_budget.tsv` only through the existing runner.

`destroyBody`, joint removal, transform setters and `finishStepPostSolve` occur before the include location. Add forward declarations for internal lifecycle hooks after defining `PhysicsWorld`.

**Storage.** Keep stable per-tendon records containing the normalized definition, participant handles, hinge histories, wrap histories, three row impulses, merged Jacobian entries and a fault. Allocate each record's capacity when adding the tendon. Persist only generational body/joint handles; resolve dense indices into caches. Guard all new work by tendon-record presence so worlds that never used tendons execute the old path.

No allocation is allowed during steady-state stepping. Add `WorldScratch.islandTendons: seq[seq[int32]]`. Extend `reserveScratch` to reserve it and tendon event capacity when tendon records exist. Adding the first tendon or restoring a snapshot performs equivalent lazy reservation. Partitioning may grow capacity when topology first grows, like existing island arrays.

## 4. Geometry and wrapping

### 4.1 Transmission

`L = Σ_b weight_b L_b`, and `L̇ = J v`. Fixed tendons use `L = offset + Σ_j coef_j q_j`. Tension applies generalized impulse `−Λ Jᵀ`.

- Straight segment `A → B`: `d=B−A`, `l=|d|`. If `l>0`, add `−d/l` to A and `+d/l` to B. If exactly zero, add zero length and zero gradient. Use no epsilon cutoff for ordinary straight segments.
- At a body site add linear gradient `g` and angular gradient `(p−x_body)×g`. Intermediate sites receive both adjacent segments.
- For an obstacle centered at `c`: `g_c=−(g_A+g_B)`, `τ_c=−[(A−c)×g_A+(B−c)×g_B]`. Add `g_c` to the obstacle body and `τ_c+(c−x_body)×g_c` to its angular gradient. Side sites exert no force.
- Merge contributions from the same body before computing effective mass. Accumulate merged entries in ascending dense-index order.
- Compute endpoint vectors relative to obstacle centers first.

### 4.2 Selecting a wrapped route

For each segment A → obstacle → B:

1. Compute relative vectors from the obstacle center. For a cylinder, project endpoints onto the plane perpendicular to its unit axis; `Δz=(B−A)·axis`. Let `p,q` be sphere vectors or cylinder projections and `r_A=|p|`, `r_B=|q|`. If either endpoint **or the side site** is inside or on the surface, record a geometry fault.
2. If the 3D endpoints are exactly equal, return zero length and zero gradient and clear wrapping history. Do not create a full loop.
3. The straight segment is clear if the minimum distance from the center to the closed segment (sphere) or its projection (cylinder) is ≥ `R`. Tangency is clear. If there is no side site and the segment is clear, return the straight path and mark history unwrapped.
4. Set `e1=p/r_A`, `eB=q/r_B`, `φ=atan2(|p×q|,p·q)`. Set `ε_p=1e-10` for f64 and `1e-5` for f32.
5. If `|e1×eB|>ε_p`, set `n=normalize(e1×eB)` and `e2=n×e1`.
6. Otherwise choose a fallback plane, covering antipodal endpoints and distinct endpoints in the same direction. Try: (a) previous wrapped arc midpoint, (b) side-site vector, (c) deterministic basis. For (a) and (b), project perpendicular to `e1`, and for cylinders also perpendicular to the cylinder axis. Accept if projected length exceeds `ε_p` times the candidate length. For (c), a sphere uses the first vector of `duffOnb` applied to `e1` in the obstacle-local frame, then rotated to world; a cylinder uses `axis×e1`. Normalize as `e2` and set `n=e1×e2`.
7. Direction `σ=+1` by default. With a side site, take its relative vector (projected for a cylinder) as `S0`, then project into the plane: `S=e1(S0·e1)+e2(S0·e2)`. If `|S|≤ε_p|S0|`, keep σ=+1. Otherwise compute `a1=atan2((e1×S)·n,e1·S)` and `a2=atan2((S×eB)·n,S·eB)`, mapping −π to +π. Set σ=+1 if `|a1+a2−φ|<π`, otherwise σ=−1.
8. `β_A=atan2(sqrt((r_A−R)(r_A+R)),R)`, likewise `β_B`. Arc `α=φ−β_A−β_B` for σ=+1, or `2π−φ−β_A−β_B` for σ=−1. If σ=+1 and the straight segment is clear, or α≤0, use the straight path. An opposite-side choice can remain wrapped even when the straight segment is clear.
9. Start angle `θ_A=σβ_A`, end angle `θ_B=θ_A+σα`; tangent points are `R(cos(θ)e1+sin(θ)e2)`. Planar length is `S_len=sqrt((r_A−R)(r_A+R))+sqrt((r_B−R)(r_B+R))+Rα`. A sphere uses this length. A cylinder uses `L=sqrt(S_len²+Δz²)`; multiply planar gradients by `S_len/L`, then add `−(Δz/L)axis` at A and `+(Δz/L)axis` at B. Distribute cylinder debug-polyline axial displacement proportionally to planar distance.
10. Store the arc midpoint direction at `(θ_A+θ_B)/2` in obstacle-local coordinates and whether the route was the opposite route. Straight paths clear the wrapped midpoint.

**Discrete switches.** Before replacing history, discard all three warm impulses if any element switches discontinuously:
- previous and current are wrapped: construct the current alternative arc in the other direction; if the previous midpoint has a larger dot product with the alternative midpoint than with the selected midpoint, it is a switch;
- previous opposite route → current straight, or previous straight → current opposite route.

Smooth lift-off and touch between a straight path and the short route retain warm impulses. Increment `routeSwitches` at most once per tendon per substep. Default shortest paths can switch at antipodes, and winding selection can switch at its winding cut. These discontinuities are not faults. Sphere side selection does not guarantee 3D homotopy preservation.

### 4.3 Fixed-tendon coordinates

Use the normalized reference vectors and axes of `solveOneJoint` in `joints.nim`:
- Hinge: `θ=atan2((refA×refB)·axisA,refA·refB)`. Initialize the stored unwrapped angle to the current angle. Each update adds the difference wrapped into (−π,π]. B angular gradient is `+coef·axisA`; A is its negative. Rotation per substep must remain below π for unambiguous unwrapping.
- Prismatic: `a` is normalized local X of `localFrameA`; `d=(p_B+r_B)−(p_A+r_A)`; `s=d·a`. B: linear `+a`, angular `r_B×a`. A: linear `−a`, angular `−r_A×a+a×d`. Multiply by `coef`.

## 5. Solver-loop insertion points

Implement shared internal procedures `prepareTendon(w, ti, h)`, `warmStartTendon(w, ti)`, `solveTendon(w, ti, h, useBias)` and `accumulateTendon(w, ti, h, substep)`. Rows are solved in order **elastic/bilateral → hard → muscle**. Tendons are visited in ascending slot order.

| Kernel | Exact insertion |
|---|---|
| Serial `runSerialSubsteps`, `world.nim:7215` | After `stepPreSolveFieldsSubstep(h)`, prepare all intact tendons. In either branch of `enableWarmStarting`, warm-start or reset tendons after joints. In every velocity iteration, solve tendons with bias after `solveJoints(..., true)`. After position integration, if relaxation is enabled, relax tendons after `solveJoints(..., false)`. Accumulate tendons after `accumulateJointSubstepImpulses` and before `stepPostSolveSubsystemsSubstep`. Applies to `soCanonical`, `soColoredScalar` and `soColoredSimd`. |
| Team `substepTeamWorker`, `world.nim:7489` | Set `hasSerialTail = ovLen > 0 or w[].joints.len > 0 or w[].hasActiveTendons()`. After the existing pre-solve barrier, add a preparation section on thread 0 followed by a barrier, independent of whether pre-solve fields are active. Thread 0 performs tendon warm start, biased solves and relaxation immediately after the corresponding joint calls, inside existing serial-tail barriers. At worker end, thread 0 accumulates tendons after joints; `stepParallelUnchecked` then runs post-solve subsystems. Every barrier condition must be uniform across team threads. |
| Island `islandTaskWorker`, `world.nim:7558` | Use `w.scratch.islandTendons[isl]`. Prepare assigned tendons after integrating island body forces and before contact warm start. Warm-start/reset after island joints; solve after joints in each velocity iteration; relax after joints; accumulate after joint accumulation. |

`hasActiveTendons` means at least one intact live tendon. Do **not** add tendons to `hasActivePreSolveFields` or `hasActivePostSolveSubsystems`, and do not put tendons into contact color buckets.

**Preparation**, once per substep: resolve handles; use `bodySubstepTransform`; update hinge angles; evaluate path and merged Jacobian; advance winch and activation; freeze muscle linearization from velocity **before** tendon warm start; freeze effective inverse mass.

`Jv=Σ_b [g_b·v_b+gθ_b·ω_b]`, including kinematic velocities. Static bodies contribute zero velocity.
`W=Σ_dynamic [m_b⁻¹|g_b|²+gθ_b·I_b⁻¹gθ_b]`.
Apply impulses only to dynamic awake bodies. Static and kinematic bodies never receive tendon impulses. The current rigid-body position integrator (`integrateBodyPosition`) advances only dynamic bodies. Slice 74 therefore reads kinematic velocities in `Jv` but does not add kinematic position integration; do not write tests assuming that kinematic poses advance automatically.

If `W=0`, zero all row impulses of that tendon and skip its rows. Control state still advances. If every spatial branch has zero length, the muscle row is zero.

If geometry is invalid at preparation, record the fault on that tendon, zero its impulses and skip it for the rest of the frame. Continue other tendons so the final diagnostic is independent of scheduling.

## 6. Islands, sleeping and non-dynamic participants

Participants are every site body, wrapping obstacle and body-attached side site, plus both bodies of every fixed-tendon joint.

1. At the beginning of each positive frame, clear previous tendon break events and frame accumulators alongside `lastBrokenJoints` in both `stepUnchecked` and `stepParallelUnchecked`.
2. In `prepareIslandsAndColors`, before `buildIslandsInto`, visit intact tendons. A tendon is **driven** if its winch can still move, its muscle activation and excitation differ by more than `1e-4`, or any kinematic participant has nonzero linear or angular velocity. Wake every dynamic participant of a driven tendon.
3. Connect dynamic participants of each intact tendon with star edges from the first dynamic participant to the others, **including slack tendons and side-site bodies**. Never connect through static or kinematic bodies. Repeat wake propagation until no body wakes: if any dynamic participant is awake, wake all dynamic participants of that tendon. Use existing island edges and `buildIslandsInto`.
4. Assign each tendon with dynamic participants to the island of its first dynamic participant in definition traversal order. Add `4 + Jacobian entry count` to `islandWork`.
5. **All dynamic participants asleep:** freeze the tendon completely, preserving activation, commands, rest length, impulses and reported tension. On waking, reuse preserved warm impulses.
6. **No dynamic participants:** advance winch and activation and update geometry history once per substep; report zero tension. Serial and team kernels include these tendons in their normal pass. Island dispatch collects them in a reserved list; after island workers finish and before `finishStepPostSolve`, advance each through all frame substeps in ascending order. Record geometry faults normally.
7. In `finishStepPostSolve`, prevent an island from sleeping if any intact tendon assigned to it is driven. A steady muscle may sleep. A winch that reached its target or length bound may sleep; a winch temporarily stalled by its force limit remains driven.
8. Rupture wakes participants during accumulation. Broken tendons are excluded from connectivity from the next frame onward.

## 7. Impulse laws, warm starting and relaxation

### 7.1 Elasticity and slack damping

Freeze **end-gated damping**. `C=L−restLength` at the beginning of the substep after the winch update; `D=h(hk+c)`. If `k=c=0`, reverse any elastic warm impulse already applied in this substep and set the row to zero.

`N=[hk C+D(Jv+W Λ)]/[1+D W]`.

- Bilateral: new impulse = `N`.
- Unilateral: new impulse = `max(0,N)`. If `C≤0` and new impulse > 0, compute `v_new=Jv−W(new−Λ)`; if `C+h v_new≤0`, set new impulse to 0.
- Apply `−(new−Λ)Jᵀ` and store the new impulse.

Damping-only tendons (`k=0,c>0`) are supported. Damping never pushes. Relaxation uses the same formula and the **same frozen C and Jacobian**. If a warmed tendon becomes slack, the projected solve reverses the impulse applied at the beginning of the current substep.

### 7.2 Hard limit

For `tlHard`, the limit is `restLength`; for elastic tendons with an optional hard limit, it is `maxLength`. Let old and new limits be before and after this substep's winch motion, `v_w=(newLimit−oldLimit)/h`, `C_old=L−oldLimit`, `C_new=L−newLimit`.

Biased phase:
- if `C_new<0`: bias = `C_new/h`;
- else if `C_old≤0`: bias = `C_new/h`, because only this substep's winch command created the violation;
- else: bias = `max(0, min(0.2×C_old/h, 4 m/s)−v_w)`.

Relaxation: evaluate end length at updated substep poses using a temporary copy of current routing history; do not change stored history. Keep the frozen Jacobian. Set `C_end=L_end−newLimit` and bias = `−v_w+min(C_end,0)/h`. With no winch motion this reduces to Note 294's rule.

Both phases: `new=max(0, Λ+(Jv+bias)/W)`. Hard tendons have no restitution. If relaxation is disabled, retain biased-phase results. If relaxation detects invalid geometry, record the tendon fault and skip that tendon for the remainder of the frame.

### 7.3 Warm starting

- If `enableWarmStarting`, scale each stored row by `h/h_previous` when a previous h exists, and apply the sum once along the new Jacobian.
- If disabled, reset all rows to zero.
- Discard stored impulses, without reversing motion from a previous substep, on a discrete route switch, participant teleport, `setTendonRestLength` or `setTendonMaterial`. New tendons start at zero. Normal winch motion and CoM shifts retain warm impulses.
- Accumulate frame impulses and work once per substep after relaxation, then check rupture. Muscle work itself is accumulated for each applied muscle increment, as defined below.

### 7.4 End-of-frame restitution

Add no tendon pass after `applyRestitution`, `restitutionTeamWorker` or island restitution. A bounce may temporarily increase extension rate until the next substep. S74-9 records this residual.

## 8. Winches and muscles

### 8.1 Winch

- `setTendonWinch(rate)`: negative reels in, positive pays out. Clamp a finite command to `±winchMaxRate`; store `twRate`.
- `setTendonWinchTarget(target)`: require target within `[minRestLength,maxRestLength]`; store `twTarget`; move at `winchMaxRate` and stop exactly at the target.
- Each prepared substep computes a proposed change clamped to rest-length bounds. If reeling in, `winchMaxForce>0`, and previous substep absolute total tension **>** `winchMaxForce`, cancel the change and set `winchStalled`. Otherwise clear the flag and apply it. Paying out is never blocked by the force limit. This feedback limiter may exceed its limit during the first substep or a sudden load.
- Move any optional hard maximum by the same delta, preserving `maxLength−restLength`.
- Winch work: for elastic or bilateral elasticity, add the exact change in spring energy caused by changing rest length while holding L fixed. For a hard row, add `−τ_hard×ΔL_limit` at accumulation using that substep's final hard tension.

### 8.2 Muscle

Advance activation once per substep: `act←u+(act−u)exp(−h/τ)`, where τ is `activationTime` if `u>act`, otherwise `deactivationTime`. Reject excitation outside [0,1].

- `ℓ=(L−tendonSlackLength)/optimalLength`, `f_L=exp(−((ℓ−1)/0.45)²)`.
- `s=−v`: for `0≤s<v_max`, `f_V=(v_max−s)/(v_max+s/0.25)`; for `s≥v_max`, `f_V=0`; for lengthening, `e=−s`, `f_V=1+(eccentricRatio−1)e/(e+v_max/4)`.
- Freeze `A=muscleMaxForce×act×f_L`, `v0=Jv` before warm start, and `f0=A f_V(v0)`.
- Analytic slope `κ=A df_V/dv≥0`:
  - `−v_max<v0≤0`: `A×5 v_max/(v_max+s/0.25)²`;
  - `v0>0`: `A×(eccentricRatio−1)(v_max/4)/(v0+v_max/4)²`;
  - `v0≤−v_max`: 0.
- Let `U=Jv+W Λ_m`, the length rate excluding this muscle row. Compute `N=[h(f0−κv0)+hκU]/[1+hκW]`, clamp to `[0,h A eccentricRatio]`, then limit to `max(0,(U+v_max)/W)`.
- If `A=0`, set the muscle row to zero, reversing any muscle warm impulse applied this substep. Relaxation reuses frozen linearization and the same accumulator.
- Muscle work: for every applied muscle impulse change Δ, including warm start and relaxation, add `−Δ×(Jv_before+Jv_after)/2`.

## 9. Rupture and lifecycle

- Check rupture once per substep after relaxation. If `breakForce>0` and `abs(total final impulse)/h > breakForce`, mark broken, record one event containing substep index, handle and breaking tension, zero stored impulses and wake participants. The rupturing substep's applied impulse remains. Later substeps skip the tendon.
- At frame end collect per-tendon pending events and sort by (substep, tendon slot).
- `destroyBody`: before destroying the body, remove every tendon, including broken ones, referencing it as a site, obstacle, side site or through a referenced joint. Fracture inherits this through `destroyBody`; do not transfer attachments to fragments.
- `removeJoint` and joint breakage in `finishStepPostSolve`: remove dependent fixed tendons and wake survivors. Cascading removal emits no tendon rupture event.
- `setBodyPos`, `setBodyRot`, `setBodyTransform`: if the pose changed, wake dynamic participants even when the changed body is static or kinematic; discard warm impulses and wrapping history; update fixed hinge angles by the wrapped difference, preserving accumulated turns.
- `setBodyLinVel`, `setBodyAngVel`: changing a kinematic participant wakes dynamic participants of its tendons.
- `vmShiftBody`: subtract body-frame `dc` from every local site, obstacle center and side site on that body. Preserve axes and local history directions. Invalidate cached Jacobians; preparation later in the same substep rebuilds them.
- If a legacy partial restore leaves a tendon referring to a dead body or joint, remove that tendon at the next frame preparation and wake survivors.

## 10. Faults, snapshots and determinism

**Faults.** Append `nsTendon` to `NumericalSubsystem` without renumbering existing values. Use `nfOutOfRange`, field `"tendon.wrap"`, for an endpoint or side site inside/on an obstacle; use `nfNonFinite`, field `"tendon.state"`, for non-finite tendon calculations. Set phase `npPostStep`, `index` to tendon slot, and `subIndex` to branch×32+element for geometry, otherwise −1. Store faults per tendon. In `collectStepFault`, return the lowest faulting tendon slot after existing granular faults and before collision faults. Clear tendon faults at the beginning of the next guarded step. Under `npLegacyOff`, still return tendon faults, as for free-surface faults. Extend `clearNumericalFault` to retain the fault while any intact tendon still has invalid geometry.

`tryStep` and `tryStepParallel` report and latch faults **without rollback**. Only `tryStepRollback` and `tryStepParallelRollback` restore the pre-step world.

**Snapshot.**
- Append `ssTendons` as bit 14, tag `TEND`; set `NumChunkRanks=24` and tag rank 23. Update `coveredSubsystems`, `SnapshotStage`, encoding, decoding, `applySubsystems`, and `SnapshotLimits`: add `maxTendonSlots=65536` and `maxTendonElements=128`.
- Write the chunk whenever the slot array is nonempty, including removed slots, preserving generations.
- Payload begins with uint32 version 1, followed by slot count. For each slot write alive flag and generation. For live slots write the complete current definition, hinge previous/unwrapped angles, wrapping history, three warm impulses, previous h, winch command/mode/target/stall state, muscle activation/excitation, rupture state, work ledgers, last reported tensions, mean tension and route-switch count. Write the last frame's ordered break events.
- Do not serialize dense indices or Jacobians; invalidate caches after restore.
- Before committing, validate counts, enum values, finite numbers, definition invariants, slot generations, references to staged bodies and joints, unit cylinder axes and history directions, nonnegative unilateral impulses, activation range and exact chunk consumption. Historical break events may refer to subsequently removed tendons; check their slot bounds only.
- A snapshot without TEND clears destination tendons, except the existing legacy v1 partial-snapshot case, which retains them as VMAS does.
- Worlds without tendon history produce the same snapshot bytes as the previous engine.

**Hashing.** In `worldStateHash`, after variable mass, append the `TEND` marker and every persistent tendon field only if the slot array is nonempty, using the existing `StateHasher`. Exclude caches.

**Determinism.** Use canonical slot order and ascending dense-index merging, no floating-point atomics, and retain `-ffp-contract=off` from `config.nims`. Island workers write only disjoint dynamic bodies and their own tendon records.


## 11. Test plan and frozen gates

Every gate runs in **both f64 and f32**. Tolerance pairs are **f64 / f32**. Default `dt=1/60`, 4 substeps, 2 velocity iterations, warm starting and relaxation enabled, sleeping disabled unless stated. Use `g=9.81 m/s²`. Disable body damping and, except in contact tests, disable collisions through public collision filters. All dynamic tests call real world `step()`; pure kernel checks are supplementary. B1–B11 refer to Note 293 §7.

Relative error is `abs(actual−expected)/max(1,abs(expected))` in the corresponding SI unit. "Exactly" means the value is identical to the stated value. Collect sweep failures and report all of them.

Fixtures:
- **Vertical guides:** constrain hanging masses with prismatic joints along world Y to static anchors.
- **Atwood cylinder:** fixed cylinder at origin, axis Z, radius 0.5 m; masses start at (−0.5,−2,0) and (0.5,−2,0); side site (0,1,0). Upper length is `4+0.5π=5.570796 m`. Repeat with two fixed sliding guides at (−0.5,0,0) and (0.5,0,0).
- **B7 correction:** Note 293 printed `L=x+y/2`, which does not give its stated motion and accelerations. Freeze **`L=L_counter+2 L_load`**, with the 2.5 kg counterweight and 4 kg load hanging below separate fixed points. Counterweight descent `x` and load rise `y=x/2` preserve this length and give counterweight acceleration `g/7=1.401429 m/s²`.

| Gate | Test and fixture | Pass criteria (f64 / f32) |
|---|---|---|
| **S74-1** Geometry and Jacobians | B3 sphere short/opposite paths (2.040990 / 2.623903 m), B4 cylinder helix (2.290842 m), reversed paths, B5 sliding guide. Seed 292: 600 random sphere/cylinder cases; retain only samples ≥0.02 m outside obstacles and away from antipodal and lift-off transitions. Compare Jacobians against f64 central differences, ε=1e-6, on the same rounded inputs. Run one-substep zero-gravity world steps for B4 and B5. | Length error ≤ `1e-10 / 1e-4`; absolute Jacobian error ≤ `1e-6 / 2e-3`. B5 guide impulse magnitude divided by h equals `20√2 N` at 20 N within relative `1e-6 / 1e-3` (use the measured final tension); B4 axial force magnitude is `20×0.4/2.290842 N` within the same relative tolerance. |
| **S74-2** Side selection and degeneracies | R=0.5. Clear segment A=(−1,0.7,0), B=(1,0.7,0): same-side sites z=0,1,5; opposite side; perpendicular side. Lift-off sweep moving both endpoints' heights from 0.49 to 0.51 m in 0.0001 m increments. Repeat Note 294's 201-sample antipodal sweep and 719-sample orbit, Use dynamic endpoint bodies in zero gravity and a zero-stiffness, zero-damping tendon; prescribe endpoint velocity each frame to reach the next sample without teleporting, preserving history. Exact antipode with no history; coincident endpoints; cylinder endpoints. | Clear same-side path is straight; opposite path length 3.259865 m; length error ≤ `1e-10 / 1e-5 m`. Lift-off: each length change ≤ `0.000201 / 0.000205 m`, and transitions do not discard warm starts. Antipodal history-first sweep: maximum adjacent endpoint-gradient change ≤ `0.01 / 0.01`. Full orbit with side site: exactly one length jump > 0.05 m, near 315.5° within 1°, and that jump increments `routeSwitches` by 1. Coincident length exactly 0. Repeated queries leave `worldStateHash` unchanged. |
| **S74-3** Elastic equilibrium and oscillation | B1: 2 kg, k=200 N/m, rest length 1 m, damping `c=0.5×2×sqrt(k m)`, run 6 s. B1 undamped oscillation from +0.01 m around equilibrium and B2 two free bodies (2 and 3 kg), zero gravity; measure downward zero crossings over 2 s at 4 and 16 substeps. | Extension 0.0981 m and tension 19.62 N within 1% / 1%. Frequencies 1.591549 Hz and 2.054681 Hz within 1% / 1.5%; error at 16 substeps is smaller than at 4 substeps or below `1e-5 / 1e-3` relative. Initially slack body moving inward: tension exactly 0 at every frame. |
| **S74-4** Hard cables and analytical pulleys | B6 Atwood over cylinder and sliding guides, 1 s; B7 block and tackle, 1 s; B9 hard catch through 0.2 m slack and initial 0.02 m hard violation. Also static pulley: two equal 2 kg masses over the same cylinder, 2 s. | Atwood velocity 1.962 m/s and tension 23.544 N; B7 counterweight velocity 1.401429 m/s and load velocity half of it, within 2% / 3%. Static pulley tension 19.62 N within 1% / 2%, displacement ≤ `1e-4 / 5e-4 m`. Hard violation ≤ `1e-4 / 5e-4 m` for initially feasible cases. Catch: accumulated tendon impulse over 1 s equals gravity impulse `9.81 N·s` within 2% / 3%; final speed ≤ `1e-4 / 1e-3 m/s`. Initial 0.02 m violation falls below `0.001 / 0.0015 m` within 1 s. Unilateral components always ≥ 0. |
| **S74-5** Fixed tendons | B8 drum: hinged wheel inertia 0.5 kg·m², hanging 2 kg, `L=1−s−0.1θ`, where prismatic `s` is upward and positive wheel angle unwinds the load; 1 s. B10 antagonistic pair, each k=100 N/m, arm 0.05 m, rest length 0.9 m; frequency 0.251646 Hz measured over 12 s. Drive hinge motors at ±4 rad/s for 2 s. Finite-difference prismatic Jacobian with off-axis displacement (0.3,0.2,0). Two free dynamic bodies connected by a hinge, with no static support, coupled by a bilateral fixed tendon on that hinge. | Drum acceleration 0.377308 m/s² and tension 18.865385 N within 2% / 3%; B10 frequency within 2% / 3%. Unwrapped angles ±8 rad within absolute `1e-5 / 1e-3 rad`. Prismatic Jacobian error ≤ `1e-6 / 2e-3`. Bilateral coupling: total system angular momentum changes by ≤ `1e-8 / 1e-3 N·m·s` over 1 s. |

| **S74-6** Winch and muscle actuation | Hard winch lifts a 2 kg load by target rest-length change −0.5 m at 0.5 m/s; then hold 1 s. Repeat with elastic k=400 N/m and damping 40 N·s/m. Elastic anchored load, k=1000, reeling at 0.5 m/s, force limit 20 N: stalls, then pays out. Check combined elastic/hard limit shifts. B11 activation: dt=1/100, step excitation 0→1 for 0.01 s, then 0 for 0.04 s. Muscle-only 0.1 kg mass, 500 N, initial activation 1, maximum shortening speed 2 m/s, 20 substeps. Hinged finger driven by a muscle closes onto a static contacted obstacle, then releases with a passive return spring. | Hard lift: height change 0.5 m within `0.002 / 0.005 m`. Both lifts: settled tension 19.62 N within 1% / 2%; elastic settled height equals hard height minus 19.62/400 within `0.002 / 0.005 m`. Target and bounds overshoot ≤ `1e-6 / 1e-5 m`. Winch work > 0. Limited winch stops within one substep after tension first exceeds 20 N and peak tension ≤ 26 N in both precisions; payout still occurs. Hard-limit gap changes ≤ `1e-10 / 1e-5 m`. Activation: 0.632121 then 0.232544, absolute error ≤ `1e-6 / 1e-5`. Muscle shortening speed ≤ 2.000001 / 2.0001 m/s and final speed ≥ 1.98 / 1.98 m/s. Finger reaches the obstacle within 2 s with penetration ≤ `0.002 / 0.005 m`; after 2 s of release its opening angle returns within 0.1 / 0.1 rad of its initial angle. |
| **S74-7** Slack damping and combined limits | Note 294 damping sweep through world steps: 7 speeds {0.1,0.5,1,2,5,10,100} m/s × 6 initial C {−0.2,−0.01,−0.001,0,0.0005,0.02} m; 1 kg, k=1000, c=100, zero gravity, dt=1/240 with one substep, 60 frames. Slow case C=−0.001 m, v=0.1 m/s. Combined elastic k=1000, c=5, hard allowance 0.02 m, start C=−0.1 m, v=5 m/s. | Total 42 cases per precision. Slow case impulse exactly 0. Energy ≤ 1% / 2% above initial energy; tension ≥ 0 exactly. Combined limit violation ≤ `1e-4 / 5e-4 m`; hard tension > 0 on at least one frame; reported total equals sum of components within `1e-10 / 1e-4 N`. |

| **S74-8** Energy and momentum invariants | Zero gravity, 2 s: two dynamic endpoint bodies connected by a stretched elastic tendon around a dynamic sphere; repeat with a dynamic cylinder. Give all bodies common initial velocity (0.2,−0.1,0.3) m/s. Add a hard-tendon and a slack-to-taut elastic case. Active cases: separate winch and muscle acting between two free bodies. Normalize passive energy by `E_scale=K_relative(0)+U(0)`; active cases use the same scale plus absolute accumulated actuator work. | Linear drift ≤ `1e-9 / 1e-3` × `P_scale`, where `P_scale=max(1 kg·m/s, Σ m_i\|v_i(0)\|)`. Angular drift about the origin ≤ `1e-8 / 1e-3` × angular scale defined below. Every frame: `E(t)−E(0) ≤ (0.01 / 0.02) E_scale` for passive cases; for active cases `E(t)−E(0)−W_winch−W_muscle ≤ (0.02 / 0.03) E_scale`. |
| **S74-9** Contacts, rupture and restitution | Crane with 2 kg crate and floor: suspend, pay out until slack, rest 2 s, reel back in; elastic and hard variants. Rupture: 1 kg body attached to a fixed anchor, k=1000, initial extension 0.01 m, break force 5 N, zero gravity; repeat with 50 N. Restitution: 1 kg ball falls onto a floor with restitution 0.8 at initial downward speed 2 m/s; a fixed tether anchored below the floor limits upward rebound (fixture in §11.1). | During the final second on the floor, tendon tension exactly 0; crate speed ≤ `0.01 / 0.02 m/s`; penetration ≤ `0.002 / 0.005 m`. Re-lift returns to initial suspended height within `0.002 / 0.005 m`. At 5 N exactly 1 rupture event over the run; at 50 N exactly 0. After rupture, released body follows constant velocity within `1e-8 / 1e-4 m` over 0.5 s. Restitution: record the outward residual speed at the first frame ending above or at the tether limit; during the following frame, if the ball remains at or beyond the limit at frame start, its end-of-frame outward speed must be ≤ `0.01 / 0.02 m/s`. Maximum violation over 2 s ≤ `0.005 / 0.01 m`. |
| **S74-10** Adversarial sweep | Seed 294. Cartesian sweep: mass ratios {1,100,1000}, initial lengths {0.01,1,100} m, separating speeds {0.1,1,10,100} m/s, laws {k=0 with c=10; k=10; k=1000; k=1e6; hard}: **180 cases per precision**, 30 frames each, zero gravity, lighter mass 1 kg. Add 10 cases at mass ratio 100 and length 1 m: five laws × dt {1/30,1/240}, speed 10 m/s. Add corner cases: coincident sites, near tangency, antipodes, endpoint inside obstacle, both sites on one body, all-static, kinematic anchor, redundant tendons, closed three-body loop, abrupt side change. | 0 non-finite valid cases. Unilateral tension ≥ 0 exactly. Momentum drift ≤ `1e-7 / 2e-2` × `max(1, Σ m_i\|v_i(0)\|)`. Hard violation ≤ `max(1e-4, 1e-5 L₀) / max(5e-4, 2e-4 L₀) m`. Energy gain ≤ 1% / 2% of initial kinetic plus elastic energy. Inside-endpoint case produces the specified fault. |
| **S74-11** Validation, lifecycle, CoM and rollback | Reject NaN/Inf, invalid radii, negative stiffness, zero weight, excessive counts, adjacent obstacles, unsupported joints, stale body/joint handles and initial inside points. Destroy site, obstacle and side-site bodies separately; remove and break referenced joints; fracture a parent; reuse slots. CoM and fault procedures below. | Every invalid addition raises `TendonError`; 0 mutations to world hash or tendon count. Each cascade removes exactly its dependent tendons; every stale operation returns false. Reused slot has a different generation. CoM invariant error ≤ `1e-9 / 1e-4 m`. Fault reports `nsTendon` and the lowest faulting slot, identically in serial and parallel. `tryStep` reports without restoring; both rollback APIs restore the exact pre-step hash. Passing `ArtHandle` to `tendonSite` fails compilation. |
| **S74-12** Team dispatch, islands and sleeping | Force team dispatch with colored scalar and SIMD modes, 128 additional contact pairs, `minIntraIslandContacts=1`, `minParallelIslands=100000`, and **no joints and no overflow contacts**; add a separate tendon-connected pair. Force island dispatch with ≥2 islands and `minParallelIslands=2`. Connect three dynamic bodies through one initially slack tendon; repeat with the third body only as a side site. Add static/static and kinematic/static winches and muscles in the same worlds. Let a suspended damped load sleep; separately wake it by moving its static support, setting kinematic support velocity, starting a winch, or changing muscle excitation. | Serial and parallel hashes exactly equal. Sleeping tendon state unchanged for 60 frames. Each wake trigger wakes all connected bodies by the end of the next frame. Active winch island spends 0 frames asleep while moving. Non-dynamic winch advances exactly `substeps` times per frame: rest-length change equals requested rate×dt within `1e-10 / 1e-5 m`. |
| **S74-13** Warm start and relaxation | Isolated 1 kg body, zero gravity, elastic k=200, initial extension 0.1 m: one substep with 1, 2 and 8 velocity iterations, with relaxation on and off. Then two-mass chain from Note 294 for 2 s with all four combinations of warm starting and relaxation. Warm release: 1 kg body, fixed anchor, k=1000, initial extension 0.01 m, inward speed 2 m/s, zero gravity; continue until slack. Change dt between frames from 1/60 to 1/120 while suspended. | Isolated tension equals `k(C+h v_end)` within absolute `1e-8 / 1e-3 N`, and differs between iteration counts by no more than that amount. Chain settles near 39.24 N (upper) and 29.43 N (lower); average tension over final 0.5 s within 2% / 3%, using chain damping c=40 N·s/m. In the first substep-only frame that begins slack and moves inward, body velocity is unchanged within `1e-8 / 1e-5 m/s` and tension is exactly 0; run release at dt=1/240, one substep. After dt change and 2 s settling, suspended tension matches mg within 1% / 2%. |
| **S74-14** Determinism, transformation and precision | Build a mixed scene with wrapped dynamic obstacles, two winches, a muscle, fixed hinge tendon and a rupture. Run 120 frames with serial `step`, repeated serial `step`, `stepParallel` with 1 and 4 threads forcing team and island dispatch, and `tryStep`; repeat under ARC and ORC. Also run S74-3/4 fixtures after rotating the whole scene and gravity by 0.7 rad about normalized axis (1,2,3), translating by (100,−100,50) m. | Same-precision hashes exactly equal: 0 differing bits/hashes. Compare transformed trajectories mapped back to original coordinates over 1 s: position error ≤ `1e-6 / 0.01 m` for elastic moderate-stiffness cases and Atwood. Compare corresponding f32 and f64 original trajectories over 1 s: position difference ≤ 0.01 m. |
| **S74-15** Snapshots and backward compatibility | Save with `saveCheckpoint` mid-wrap, mid-activation and during winch motion; save another state after rupture and slot removal. Restore and continue 60 frames. Restore an old tendon-free snapshot into a world containing tendons. Corrupt TEND data with CRC recomputed so semantic validation is exercised: truncation, bad count, invalid enum, NaN, stale reference, negative unilateral impulse. Run existing tendon-free reference scene against `tests/slice71_reference.tsv`. | Restored and continued hashes exactly equal; re-saved bytes exactly equal. Old snapshot restores 0 tendons. Every corrupt snapshot is rejected and leaves destination hash unchanged. Tendon-free reference hashes exactly match existing baselines; removing all tendons still preserves generation history in its own snapshot. |
| **S74-16** Performance, example, benchmark and packaging | Run `examples/tendon_crane.nim`, benchmark `tendon_world`, allocation audit, extracted widget tests, `nimble install` and `nimble verify_pkg`. | 0 steady-state allocations after 20 warm-up frames over 100 measured frames. Serial and 4-thread benchmark hashes exactly equal. Example exits 0 and meets crane criteria of S74-9. Every new test file runs in ≤ 60 / 60 s; full build-cycle suite has 0 failures and remains within existing suite budget. Record median benchmark time; timing itself is reported, not assigned an invented threshold. |

### 11.1 Additional fixture procedures

- **Angular momentum scale (S74-8):** `max(1 kg·m²/s, Σ_i (|x_i(0)| m_i |v_i(0)| + |I_i ω_i(0)|) + 2 s × P_scale × |v_center(0)|)`. Use spherical endpoint and obstacle bodies so inertia is isotropic. Keep wrapped routes away from discontinuous switches during these two seconds.
- **Finger (S74-6):** hinged finger rotates about a fixed world anchor; initial angle 0, gravity disabled. A muscle pulls toward +1 rad. Place the contacted obstacle so it stops the finger at +0.5 rad. Add a separate passive fixed tendon pulling back toward 0 with stiffness small enough that the muscle closes the finger: muscle maximum force 50 N, fixed coefficient −0.1 m/rad (so contraction increases angle), return tendon coefficient +0.1 m/rad, rest length 1 m, initial length 1 m, return stiffness 20 N/m. Use one finger coupled to the fixed anchor for both fixed tendons.


- **Restitution (S74-9):** gravity 0; floor top at y=0; ball radius 0.25 m, initial center y=0.28 m, velocity y=−2 m/s; restitution 0.8 on the ball and floor. Fixed tether anchor at y=−2 m; hard length 2.30 m, which allows the ball center to rise to y=0.30 m.
- **CoM (S74-11):** create a compound body and a zero-force tendon whose site is on that body, plus separate tendons using that body as wrapping obstacle and as side site. Before calling `addVariableMass`, record world positions from `tendonDef` and `bodyTransform`. Call `addVariableMass` with an offset dry or liquid center of mass, and compare world positions immediately afterwards. Then drain the body for 120 frames: for every attachment, stored local coordinate plus `comShiftBody` remains equal to its initial local coordinate.
- **Fault (S74-11):** create two valid wrapped tendons and move one endpoint of each inside its obstacle with `setBodyPos`. The diagnostic must identify the lower tendon slot. Restore the endpoints or remove/cut tendons to clear the fault. Repeat with rollback APIs.
- **Warm-release check (S74-13):** use a single 1 kg body and one substep per frame. The assertion applies to the first frame whose starting length is below rest length and whose velocity points inward.

### 11.2 Example and benchmark

**`examples/tendon_crane.nim`:** deterministic, noninteractive crane. A 2 kg crate hangs over a cylindrical guide from a winch. Lift it, lower it onto a static floor until the tendon is slack, then lift again. Print a small set of phase summaries and exit nonzero if the crate or tendon state is non-finite or the sequence fails. Use only public world APIs.

**Benchmark:** register `tendon_world` in `benchmarks/bench_suite.nim` through `shouldRunScene`, retaining existing CLI filters. Scene: 100 tendons, alternating sphere and cylinder routes, with 3 dynamic bodies per tendon where the obstacle is dynamic; half elastic, half hard; every tenth tendon has a winch. Run f32 and f64, serial and 4 threads. Add it to hash validation and allocation audit paths. Use existing `benchmarks/bench_harness.nim`.

## 12. Cycle 294 prototype measurements

`vault/prototypes/cycle294_tendon_freeze_probe.nim` is a standalone reduced model, not an in-engine implementation.

~~~sh
nim c -r -d:release --hints:off --warnings:off --parallelBuild:1 --nimcache:/tmp/c294/nimcache -o:/tmp/c294/probe vault/prototypes/cycle294_tendon_freeze_probe.nim
~~~

| Probe | f64 | f32 |
|---|---|---|
| Accumulated implicit muscle, all four warm-start/relaxation combinations | final shortening speed 2.000000 m/s | same |
| Hard winch without feed-forward, reeling at 0.5 m/s | maximum violation 0.008333 m; speed at end of reel 0.000000 m/s | same |
| Hard winch with feed-forward (§7.2) | maximum violation 0.000000 m; speed −0.500000 m/s | 0.000000 m; −0.499999 m/s |
| Undamped suspension frequency error at 4 / 8 / 16 substeps | 0.0578% / 0.0145% / 0.0036% | 0.0578% / 0.0144% / 0.0036% |

The Atwood cylinder fixture's upper length was 5.570796327 m, equal to `2y+πR`. These measurements motivated retaining winch feed-forward during hard relaxation and tightening the frequency tolerance from the draft 3% to 1% / 1.5%.

## 13. Out of scope for v1

- **Reduced-coordinate articulation attachments:** reject explicitly; no articulation overload or direct coupling. Note 294 showed that treating articulation links as independent is incorrect.
- Soft-body, cloth, particle, Cosserat-rod and mooring attachments; transferring attachments to fracture fragments.
- Capstan friction, frictional via-points, inside wrapping, finite cylinder ends, and consecutive obstacles without an intervening site.
- Tendon mass, sag, bending, drag, collision of the tendon curve itself, and multiple windings.
- Mixed spatial and fixed terms within one tendon; negative spatial weights; bilateral spatial tendons.
- Repairing a ruptured tendon in place: remove and recreate it.
- Parallel colored tendon solving and post-restitution tendon correction.
- Changing existing prismatic joint motor/limit behavior.
- Experimental muscle fitting and mandatory MuJoCo/OpenSim comparison.

## 14. Cartograph reuse and new widget

Searched all 63 current manifests under `.cartograph/library` (excluding history) and scanned current widget contents for tendon, pulley, winch, geodesic, capstan and muscle. No existing widget implements a routed tendon or these analytical wrapping paths. The only linked department is **woodworking**, unrelated to this solver. Fifty-eight manifests declare Nim; five modeling widgets are Python or OpenSCAD and provide no Nim implementation. The source files of every reused widget below are byte-identical between the library and `src/cg/`.

| Reuse | Verified Nim support and use |
|---|---|
| `universal-onb3d-nim` 1.0.0 | Pure Nim, `T: SomeFloat`; `duffOnb` for deterministic antipodal fallback through the world adapter. |
| `universal-quat3d-nim` 1.0.0 | Pure Nim, `T: SomeFloat`; rotate local attachments and history through existing `nim_physics/math/quat` wrappers. |
| `universal-finite-check-nim` 1.1.0 | Pure Nim, float32/float64; validate API inputs and solver results. |
| `universal-binary-codec-nim` 1.0.0 | Pure Nim; encode/decode TEND through existing snapshot helpers. |
| `universal-fp-state-hash-nim` 1.0.0 | Pure Nim; hash persistent tendon state through existing `StateHasher`. |
| `universal-bench-stats-nim` 1.0.0 | Pure Nim; benchmark timing and allocation statistics through existing benchmark harness. |
| `universal-union-find-nim` 1.0.0 | Pure Nim; reuse indirectly through existing island construction, rather than adding a separate connectivity graph. |

Not selected: `universal-gen-arena-nim` 1.2.0 is Nim but uses swap-removal for dense storage; stable joint-style slots preserve canonical order. `universal-mooring-cable3d-nim` 1.1.0 and `universal-swing-twist3d-nim` 1.0.0 are Nim references only. Defer `universal-featherstone-aba-nim` 1.2.0 (articulations) and `universal-hypergraph-coloring-nim` 1.0.0 (parallel tendon coloring). Import widgets from `src/cg/`; do not duplicate installed implementations.

**New widget: `universal-tendon3d-nim` 1.0.0.** Extract only pure kernels into `src/tendon3d_lib.nim`, generic over `T: SomeFloat`, with no world, body or joint dependencies. The engine must import this installed widget.

Widget validation plan:
1. Closed-form sphere and cylinder lengths, reversed paths, lift-off, side selection, antipodal fallback and inside-point error returns, in f32 and f64, using S74-1/2 tolerances.
2. Finite-difference gradients and merged opposite wrenches: endpoints plus obstacle give zero net force and torque, absolute ≤ `1e-10 / 1e-4` for unit-scale cases.
3. Elastic, bilateral, hard and muscle impulse units: nonnegative unilateral impulses, warm-start release, iteration invariance, slack gating, and muscle speed limit.
4. Activation curve and zero-allocation repeated evaluation using preallocated output arrays.
5. Build cycle runs `cartograph validate`, then `cartograph checkin --no-publish`, and installs the widget into `cg/`. No publishing, production deployment, release or merge.

## 15. Build order

1. Pure widget and validation → public types → serial world integration.
2. Team and island integration, islands and sleeping.
3. Lifecycle, faults, hashing and snapshots.
4. All gates, example, benchmark and packaging.
5. In the build cycle, run the full suite only as required by the repository workflow. Do not weaken frozen thresholds; record any unmet gate as an open question.

Deferred questions: **OQ-S74-11** articulation attachments; **OQ-S74-12** capstan friction and consecutive wraps; **OQ-S74-13** post-restitution correction if the measured residual becomes problematic; **OQ-S74-14** existing prismatic joint term `a×d`.

## Sources

1. MuJoCo, XML Reference, spatial and fixed tendons. https://raw.githubusercontent.com/google-deepmind/mujoco/main/doc/XMLreference.rst
2. MuJoCo, Modeling, tendon wrapping. https://raw.githubusercontent.com/google-deepmind/mujoco/main/doc/modeling.rst
3. MuJoCo, `wrap_circle` and `mju_wrapGeom`. https://raw.githubusercontent.com/google-deepmind/mujoco/main/src/engine/engine_util_misc.c
4. Jolt Physics, PulleyConstraint. https://raw.githubusercontent.com/jrouwe/JoltPhysics/master/Jolt/Physics/Constraints/PulleyConstraint.h
5. Macklin, Müller, Chentanez, XPBD, 2016. https://matthias-research.github.io/pages/publications/XPBD.pdf
6. Wikipedia, Atwood's machine. https://en.wikipedia.org/wiki/Atwood%27s_machine
