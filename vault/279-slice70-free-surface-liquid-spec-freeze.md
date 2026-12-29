# Note 279 — Slice 70 Spec Freeze: 3D Free-Surface Liquid with Two-Way Floating and Sinking Bodies

**Cycle 278 (Slot 2 — Slice 70 Spec Freeze, Even Creative Physics Track). SPEC FROZEN.** Follows Notes 277 and 278, audited against `cc3c6f1`. Build: Cycle 279 (Slot 3). Where this note differs from the drafts, this note wins. This wake changed no `src/` or `tests/` files.

## 1. Resolutions and measured probes

Reproduce from the repository root with
`nim c -d:release --path:. -o:/tmp/c278 vault/prototypes/cycle278_freeze_probe.nim`,
then `/tmp/c278 <case> <32|64>`. Cases: `diagnose`, `trace`, `retry`, `acc64`, `cold`, `prevent`, `original`, `ghost`, `3d`, `wave`. `cycle278_diag_lib.nim` is an instrumented copy of the Cycle 277 prototype. Logs: `vault/prototypes/cycle278_logs/`. These probes are standalone; the build must put the gates on the world path.

### 1.1 (a) Ghost pressure — freeze adaptive ghost pressure

The Note 277 own-run rule extends hydrostatic pressure across a vertical liquid face into dry air. That fictitious pressure balances the liquid, so the dam remains standing. Adaptive pressure uses the hydrostatic value only where the neighbouring surface is continuous within the limits of §4.3; on a lateral face beside dry air it uses zero.

Dam break: a = 0.25 m, height 2a, tank 6a, retries enabled. Fronts are Z = x/a.

| Grid | Precision | Rule | Bulk Z(2) | Bulk Z(3) | Tip Z(2) | Tip Z(3) | Centre of mass (m), initial → final |
| --- | --- | --- | ---: | ---: | ---: | ---: | --- |
| 48×1×24 | f64 and f32 | own run | 1.0563 | 1.0563 | 1.0000 | 1.0000 | 0.2500 → 0.2500 |
| 48×1×24 | f64 and f32 | adaptive | 2.3508 | 3.5134 | 2.3749 | 3.5762 | 0.2500 → 0.0877 |
| 96×1×48 | f64 and f32 | own run | 1.0281 | 1.0281 | 1.0000 | 1.0000 | 0.2500 → 0.2500 |
| 96×1×48 | f64 | adaptive | 2.3184 | 3.4680 | 2.5268 | 3.7911 | 0.2500 → 0.0851 |
| 96×1×48 | f32 | adaptive | 2.3184 | 3.4674 | 2.5268 | 3.7905 | 0.2500 → 0.0851 |

This probe divided time only at T = 2 and T = 3, unlike the five measurement intervals in Note 278, which accounts for the small differences between the recorded fronts. With two cells in y and fixed 1/60 s world steps, adaptive tips at T = 3 were 3.5469 (f64) and 3.5483 (f32); own-run tips remained 1.0000.

Adaptive pressure preserves flat lakes exactly as well as the own-run rule. For depths 0.25, 0.265625 and 0.28 m after 120 steps, maximum relative pressure error was ≤ 6.208e-16 (f64) and ≤ 1.261e-6 (f32); maximum speed ≤ 2.813e-12 m/s (f64) and ≤ 1.751e-6 m/s (f32). With retries enabled, 32-column waves at depths 0.125, 0.25 and 0.5 m had frequency errors 2.08%, 3.34% and 4.45% in both precisions, remaining amplitudes 0.980, 0.980 and 0.977, and zero retries.

**Build decision:** implement adaptive ghost pressure only. Do not expose own-run, averaged or Gibou modes publicly.

### 1.2 (b) f32 CG divergence spike

On the 96×1×48 f32 dam, step 67 used a tiny remainder `dt = 4.709691e-11 s`, left when the prototype clipped its step to a measurement time. The pressure right-hand side contains `1/dt`, and that step produced pressure up to **3.30040e7**. Its own divergence was still 3.4332e-5 s⁻¹. Step 68 used `dt = 2.289593e-3 s` and warm-started from that pressure; its initial relative true residual was **7.5338e7**.

| Solve of the same step-68 f32 system | Iterations | CG-reported relative residual | Recomputed true relative L2 residual | Actual max divergence (s⁻¹) |
| --- | ---: | ---: | ---: | ---: |
| Original warm start | 178 | 8.0048e-6 | 1.6298e1 | 7.4783e1 |
| Restart from returned pressure (recomputed residual) | 100 | 9.4794e-6 | 2.9540e-5 | 1.1158e-4 |
| f64 dot products only, original warm start | 177 | 7.3930e-6 | 1.6726e1 | 8.5093e1 |
| Cold restart | 92 | 7.6255e-6 | 2.1757e-5 | 6.2943e-5 |
| Cold restart, f64 dot products | 92 | 7.8358e-6 | 2.2466e-5 | 6.4850e-5 |
| Entire solve promoted to f64, rounded to f32 | 132 | 8.8525e-11 | 2.5631e-6 | 1.3828e-5 |

The recursively updated f32 residual concealed the error. **f64 accumulation of dot products alone does not fix it**: the full f32 run with that change still spiked to 54.722 s⁻¹ (original full-run maximum 74.783 s⁻¹; one spike each). Retrying on actual divergence fixed the run with one restarted solve; the whole-run maximum became **1.4710e-4 s⁻¹**. Always starting cold gave 1.6189e-4 s⁻¹.

The spike is not limited to tiny measurement remainders. In the 48×2×24 f32 dam advanced by ordinary 1/60 s world steps, step 39 reached **8.3195 s⁻¹** with reported residual 9.1051e-6 and true relative residual 8.7612e-1. A restarted solve reduced it to **3.1471e-5 s⁻¹**. The corresponding f64 runs had no spikes; fine-dam maximum divergence was 1.0802e-9 s⁻¹.

A cheaper preventive rule, starting cold whenever consecutive substep lengths differ by more than a factor of two, also prevented both observed f32 spikes: maximum divergence 1.4710e-4 s⁻¹ (fine dam) and 5.9605e-5 s⁻¹ (two-layer dam), with zero retries.

Do not use the relative L2 residual alone as the acceptance test. Even the healthy first f32 step reported 9.4135e-6 while its recomputed residual was 1.8144e-5, yet its divergence was a harmless 5.7697e-5 s⁻¹. **Freeze:** equal substep partition, time-step-aware warm start, and acceptance by actual projected divergence, with a recomputed-residual restart followed by a cold restart (§4.6). Leave legacy CG unchanged.


## 2. Scope and frozen decisions

| ID | Decision |
| --- | --- |
| D1 | Opt-in free-surface mode of `EulerianFluid`, advanced by existing world `step`, `stepParallel` and `tryStep`, and by standalone `stepEulerian`. Disabled by default; disabled fluids remain bit-identical. |
| D2 | Adaptive ghost pressure; compressive unsplit VOF; RK2 semi-Lagrangian velocity advection. No surface tension, viscosity or smoke in this mode. |
| D3 | Total-pressure coupling, with hydrostatic face extrapolation and geometric-minus-voxel buoyancy correction fed back into the coupled solve. No Slice 68 explicit buoyancy in this mode. |
| D4 | Displacement strategy 3 from Note 278, with one signed persistent swept-volume ledger per fluid. |
| D5 | One completely sealed liquid domain is solved as a compatible closed system. Mixed sealed/free-surface components, multiple sealed components, and incompatible closed systems fail with a numerical error. |
| D6 | Post-integration wall containment by convex support for registered dynamic bodies. No generated colliders. |
| D7 | Actual-divergence acceptance and bounded retries. Fixed, deterministic traversal order. |

Gravity must be zero or exactly aligned with one grid axis (either sign). Domain sides are closed or periodic in opposing pairs; the gravity axis cannot be periodic. Reject open outer sides, user `eckOpen` cells, nonzero outer-wall velocities, moving user solids, `nu > 0`, nonzero `buoyAlpha`, `buoyBeta` or `vorticityEps`, and existing smoke density. `couplesRigidBodies = false` is allowed for a liquid-only grid. A body may be registered two-way with at most one fluid if either fluid is free-surface.

Deferred: arbitrary gravity directions, cut-cell body fractions, surface tension, viscosity, multiple sealed components, FLIP/APIC particles, EGRD snapshots, and corrections to legacy fully filled grids. Heave period and Ritter comparison are report-only; do not spend build time adding separate Ritter scenes.

## 3. Files and public API

### 3.1 Files

Add:
- `src/nim_physics/fluid/eulerian_free_surface_types.nim`: public configuration and statistics, internal state value types.
- `src/nim_physics/fluid/eulerian_free_surface.nim`: **included** at the end of `eulerian_grid.nim` so it can access private fields; add forward declarations in `eulerian_grid.nim`. Holds fluid-level API, classification, projection and substeps.
- `src/nim_physics/dynamics/world_free_surface.nim`: **included** by `world.nim` after the existing Eulerian helpers; before that point, declare any procedures called earlier. Holds world API, raster reconciliation, submergence and containment.
- `cg/universal_vof_transport3d_nim/`: extracted widget (§7).
- Tests, example and benchmark entries listed in §§5–6.

Change:
- `src/nim_physics/fluid/eulerian_grid.nim`: add value field `freeSurface*: EulerianFreeSurface[T]`; dispatch `stepEulerian`, `stepEulerianSolidsSet` and `stepEulerianTwoWaySolidsSet` to free-surface stepping; preserve prescribed solid state on the standalone-with-solids entry point. Extend `hashEulerianFluid`; route `projectVelocity` and `setVelocity` through free-surface classification; reject `addSmokeSphere` while enabled. `setSolidBox` remains allowed: the next step reconciles the changed user solids conservatively.
- `src/nim_physics/dynamics/world.nim`: dispatch at the beginning of each fluid iteration in `stepEulerianSubstep`, before the legacy one-way/two-way branches, so a free-surface fluid with only kinematic bodies also works. Branch in `applyEulerianBuoyancy`. Update `setEulerianTwoWay` exclusivity check and unregister handling; do not clear free-surface occupancy history on unregister.
- `src/nim_physics/dynamics/world_numerical.nim` and `src/nim_physics/numerical_validation.nim`: validation and fault delivery (§4.10).
- `cg/universal_mac_grid_poisson3d_nim/`: additive version 1.2.0.
- `tests/test_slice39_packaging_and_dedup.nim`, `tests/test_slice69_test_budget.nim`, `tests/expected_ok.tsv`, `tests/time_budget.tsv`, `tests/timings_seed.tsv`: registration only.
- `src/nim_physics.nim`: existing export of `eulerian_grid` covers the included fluid API; export `eulerian_free_surface_types` and ensure world consumers see new operator hooks, following the existing `eulerian_grid.applyExtra` export comment in `world.nim`.

No change to legacy snapshot refusal in `src/nim_physics/dynamics/snapshot.nim` is required. Never duplicate widget implementations in `src/`.

### 3.2 Fluid API

```nim
type
  FreeSurfaceConfig*[T: SomeFloat] = object
    cfl*: T                  ## default 0.4; finite, 0 < cfl <= 0.5
    activeThreshold*: T      ## default 1e-4; finite, 0 < activeThreshold < 0.5
    extrapolationLayers*: int ## default 3; 1..8
    compressive*: bool       ## default true; false selects donor-cell transport
    buoyancyCorrection*: bool ## default true
    containBodies*: bool     ## default true

  FreeSurfaceStats*[T: SomeFloat] = object
    liquidVolume*, ledgerVolume*, totalVolume*: T ## m^3; ledger is signed
    initialVolume*, addedVolume*: T               ## initialVolume + addedVolume = expected total
    displacedVolume*, redistributedVolume*: T     ## cumulative absolute transfers, m^3
    activeCells*, sealedComponents*: int
    couplingFaces*: int                           ## current two-way liquid-body faces
    pressureRetries*: int                         ## current call
    projectedDivergence*: T                       ## maximum over accepted projections in current call
    trueResidual*: T                              ## last accepted projection; recomputed relative residual
    wallContacts*: int                            ## corrections in current call

func defaultFreeSurfaceConfig*[T: SomeFloat](): FreeSurfaceConfig[T]
proc enableEulerianFreeSurface*[T: SomeFloat](f: var EulerianFluid[T]; cfg: FreeSurfaceConfig[T])
proc disableEulerianFreeSurface*[T: SomeFloat](f: var EulerianFluid[T])
func eulerianFreeSurfaceEnabled*[T: SomeFloat](f: EulerianFluid[T]): bool
proc fillEulerianLiquidBox*[T: SomeFloat](f: var EulerianFluid[T]; lo, hi: Vec3[T])
proc fillEulerianLiquidSphere*[T: SomeFloat](f: var EulerianFluid[T]; center: Vec3[T]; radius: T)
proc setEulerianLiquidFractions*[T: SomeFloat](f: var EulerianFluid[T]; fractions: openArray[T])
proc clearEulerianLiquid*[T: SomeFloat](f: var EulerianFluid[T])
func eulerianLiquidVolume*[T: SomeFloat](f: EulerianFluid[T]): T
func eulerianLiquidFraction*[T: SomeFloat](f: EulerianFluid[T]; x: Vec3[T]): T
func eulerianLiquidDepth*[T: SomeFloat](f: EulerianFluid[T]; i, j: int; gravity: Vec3[T]): T
func eulerianFreeSurfaceStats*[T: SomeFloat](f: EulerianFluid[T]): FreeSurfaceStats[T]

proc transportEulerianLiquid*[T: SomeFloat](f: var EulerianFluid[T]; dt: T)
proc projectFreeSurfaceCoupled*[T: SomeFloat](f: var EulerianFluid[T]; dt: T;
    bodies: var openArray[BodyCoupling[T]]; vel: var openArray[array[6, T]];
    gravity: Vec3[T])
```

Semantics:
- Enabling allocates all grid storage and starts with zero liquid. Re-enabling an enabled fluid replaces its configuration, preserves liquid and ledger, and invalidates the warm start. Disabling discards liquid, ledger and free-surface storage, resets effective cells from user cells, and leaves the fluid disabled. Disabling a disabled fluid is a no-op. Always start from `defaultFreeSurfaceConfig[T]()`; a zero-initialized config is invalid.
- Coordinates are world coordinates. Fills clip to the domain and do not wrap across periodic sides. Box fractions are exact products of overlap lengths. Sphere fractions use 6×6×6 midpoint samples for cells intersecting the sphere's bounding box; cells fully inside or outside are 1 or 0.
- Fill sets `C ← max(C, overlap)` and records only the actual increase. Skip user solids and current solid cells. World fill wrappers also skip cells occupied by bodies at their current poses. If a body is added afterward, the first step displaces the liquid out of that body.
- `setEulerianLiquidFractions` replaces the grid liquid, clears the swept ledger, and resets `initialVolume` to the new volume and `addedVolume` to zero. `clearEulerianLiquid` resets all liquid and volume accounting. The first nonzero fill after enable or clear sets `initialVolume`; later fills add to `addedVolume`. Every fill invalidates the pressure warm start.
- `eulerianLiquidVolume` returns **grid liquid + signed ledger**. `eulerianLiquidFraction` returns the containing cell's fraction, or zero outside the grid. `eulerianLiquidDepth(i,j,gravity)` returns the liquid thickness `h Σ C` along the gravity axis; i and j index the other two axes in ascending axis order. Zero gravity uses the z axis for this query only. Invalid column indices raise `ValueError`.
- Non-finite values, `lo[a] > hi[a]` for any axis, radius ≤ 0, wrong fraction length, fractions outside [0,1], nonzero fractions in solid cells, invalid config, and liquid operations while disabled raise `ValueError` before mutation. Queries on a disabled fluid return zero.
- `transportEulerianLiquid` performs prescribed-velocity transport only, using current velocities and solids; it is the low-level transport test entry point. `projectFreeSurfaceCoupled` classifies current liquid around the current solids and projects once without advecting. It applies gravity to the fluid faces, but does not add world gravity to the supplied body velocities. For a world-built body list it applies the same correction data cached by the world; standalone low-level calls apply only the face-pressure correction when gravity is nonzero. Zero gravity therefore gives the uncorrected exchange required by S70-7. Both procedures reject non-finite or non-positive `dt`.

### 3.3 World API

```nim
proc setEulerianFreeSurface*[T: SomeFloat](w: var PhysicsWorld[T]; fh: EulerianHandle;
                                           cfg: FreeSurfaceConfig[T])
proc disableEulerianFreeSurface*[T: SomeFloat](w: var PhysicsWorld[T]; fh: EulerianHandle)
proc fillEulerianLiquid*[T: SomeFloat](w: var PhysicsWorld[T]; fh: EulerianHandle; lo, hi: Vec3[T])
proc fillEulerianLiquidSphere*[T: SomeFloat](w: var PhysicsWorld[T]; fh: EulerianHandle;
                                             center: Vec3[T]; radius: T)
func eulerianSubmergedVolume*[T: SomeFloat](w: PhysicsWorld[T]; fh: EulerianHandle;
                                            body: BodyHandle): tuple[volume: T, center: Vec3[T]]
func eulerianFluidCorrectionWrench*[T: SomeFloat](w: PhysicsWorld[T]; fh: EulerianHandle;
                                                  body: BodyHandle): tuple[force, torque: Vec3[T]]
```

Invalid handles raise `ValueError`. The world setter also validates current world gravity. Enabling and registering two-way bodies commute. Existing `setEulerianTwoWay`, `eulerianFluidWrench`, `stepEulerian`, `step` and `stepParallel` remain the entry points. In free-surface mode, `eulerianFluidWrench` returns the time-weighted mean of total pressure plus correction wrench over the last fluid call. The correction query returns only the correction portion. An uncoupled query returns zero.

Store free-surface state as value fields and sequences, never references, so copying a world gives an independent copy. Allocate grid arrays only on enable. Preallocate per-body geometry caches at registration or enable. Scratch and coupling lists may grow during warm-up; steady-state steps must allocate nothing.

## 4. Numerical specification

### 4.1 State, classification and ordering

Persistent state: enabled flag, config, liquid fractions `C`, previous solid mask and previous stable body key per cell, raster-valid flag, signed `ledger` (float64 m³), ledger anchor cell, volume accounting, cumulative transfer statistics, previous projection `dt`, last gravity vector, and statistics. Scratch: ghost faces, divergence and residual buffers, component labels, BFS queues, retry copies and transaction backup.

Cell `c = (k*ny+j)*nx+i`. Unique faces and cells are visited in increasing cell index and axis order x, y, z; periodic aliases are visited once and then synchronized. Neighbour order is −x, +x, −y, +y, −z, +z.

Classification priority: solid (`eckSolid`) > active liquid `C > activeThreshold` (`eckFluid`) > air (`eckOpen`). Sub-threshold liquid remains stored and can still be transported. Only active-liquid cells are pressure unknowns.

Each world substep of length H:
1. Compute the fractional predictor before rigid integration (§4.5). Integrate rigid bodies and contacts as usual.
2. At the fluid hook, save the fluid transaction backup and affected body states. Contain bodies, remove predictors without adding explicit buoyancy, and rasterize bodies in the existing order: user solids, one-way bodies in arena order, then two-way bodies in registration order.
3. Reconcile occupancy changes and the ledger (§4.7). Classify and rebuild coupling faces.
4. Advance H in fluid substeps. Gravity applied by the world to bodies is not repeated.
5. Write body velocities back with Slice 68 sleep/wake rules, contain bodies again, and store occupancy history.

### 4.2 Time steps, advection and gravity

Before every fluid substep, set U to the maximum of: absolute face velocities on faces touching active liquid; absolute velocity within the extrapolated air band; `|v| + |ω| R` for each rasterized moving body, where R bounds its shape; and `0.5 sqrt(|g| D)`, where D is the largest liquid-column thickness. Let
`dtLim = min(freeSurface.cfl, f.cfg.cflMax) * h / U`, or infinity if U = 0.

With remaining time R accumulated in float64, compute `n = 1` if `R <= dtLim`, otherwise `n = ceil(R/dtLim)`. If the already used substeps plus n exceed `f.cfg.maxSubsteps`, fail. Use `dt = T(R/n)`; when n = 1 consume all remaining time. Thus every repartition divides the remainder evenly and never creates a tiny leftover substep. Never exceed the CFL limit silently.

Each fluid substep:
1. If it is not the first fluid substep of this world substep, reconcile any ledger left by the previous fluid substep (§4.7), with no raster change.
2. Extrapolate velocity into air, then advect velocity by RK2 semi-Lagrangian tracing. Free-surface mode always uses semi-Lagrangian advection, without changing the stored `f.cfg.advection`.
3. Apply outer-wall and solid face velocities.
4. Classify, apply fluid gravity, and perform the coupled projection (§§4.3–4.6).
5. Extrapolate velocity again, transport liquid (§4.4), reclassify, and advance fluid time.

Extrapolation is per velocity component, as in `cycle277_free_surface_lib.nim`: layer 0 consists of faces between non-solid cells with at least one active-liquid cell. Each further layer, up to `extrapolationLayers`, averages same-component neighbours from the previous layer. Unknown faces beyond that band become zero. Preserve prescribed solid faces and closed outer walls. If a grid axis perpendicular to gravity has one cell, keep that axis's normal velocity zero (extruded 2D test case); apply this also when gravity is zero.

Apply `dt * gravity` once to each face between two non-solid cells if at least one is active liquid, regardless of `f.cfg.applyGravity`. Do not apply gravity to prescribed solid faces.

If there are no active liquid cells, skip the pressure solve and set pressure and all unconstrained velocities to zero. Any sub-threshold liquid remains stored.

### 4.3 Adaptive ghost pressure

Let gravity be g, and let e(x) be elevation measured upward from the floor of the domain: if upward is +axis, `e = x[axis]-origin[axis]`; if upward is −axis, `e = origin[axis]+n[axis]*h-x[axis]`.

Partition each column into contiguous runs of active liquid along the upward direction. For the uppermost cell of a run, with lower elevation k*h,
`surface = (k + C[top])*h`. If `C[top] >= 0.999` and the cell immediately above is air, add that air cell's film `C*h`. Assign this surface to every cell of the run.

For each active-liquid cell l adjacent to air cell a:
- If g = 0: `p_g = 0`.
- If a is directly above l: `p_g = -|g| * (e(x_a)-surface[l])`.
- If a is directly below l: `p_g = 0`.
- If a is lateral: walk downward from a through at most two cells. On the first solid, stop with zero. On the first active-liquid cell b, use the same hydrostatic expression based on `surface[l]` if `abs(surface[l]-surface[b]) <= 1.5*h`, otherwise zero. If neither cell is liquid, use zero.

The ghost value is kinematic pressure at the air-cell centre. Add `p_g` once to the liquid cell's right-hand side. After subtracting the existing pressure gradient, correct that face by `u -= dt/h * p_g` if liquid is the lower cell, or `u += dt/h * p_g` if liquid is the upper cell. The matrix remains unchanged.

### 4.4 Conservative transport

Use the VOF widget. For each unique face between non-solid cells, with donor d, receiver r and `λ = abs(u_f)*dt/h`, compute all fluxes from the old field.
- Donor-cell transfer: `λ C[d]`.
- Compressive transfer, when `0 < C[d] < 1` and `λ <= 1`: compute `grad[b] = C[plus]-C[minus]`, substituting `C[d]` for a wall or solid neighbour. Choose the dominant axis, ties resolved toward x then y. With transfer direction s = ±1, `forward = s*grad[axis]`. If the transfer axis is dominant and `abs(forward) > 0.1`, transfer `min(C[d], λ)` when forward > 0, otherwise `max(0, C[d]-(1-λ))`. Otherwise use donor-cell transfer.
- If the sum of a donor's outgoing transfers exceeds its C, scale all its outgoing transfers by `C/sum`. Apply equal and opposite transfers to the two cells. No flux crosses walls or ordinary solid faces.

After normal transport, exchange swept volume for every moving-solid face adjacent to a non-solid cell, including kinematic and one-way bodies. Let `v_in` be the solid velocity component directed from the solid into the liquid-side cell, and use the projected final velocity. Compute `delta = v_in*dt/h * C[c]`, in face order, limiting negative delta to `-C[c]`. Set `C[c] ← C[c]+delta` and subtract the actual stored change times h³ from the ledger. Static user solids contribute no swept exchange.

Then repair bounds in increasing cell order:
- A value above 1: leave 1 and place the excess by BFS.
- A negative value ≥ −eps, where eps = 1e-13 (f64) or 2e-6 (f32): set the cell to zero and transfer the tiny deficit to the ledger. A smaller negative value fails.
- Place each positive excess with breadth-first search starting at its cell. Visit non-solid cells and traverse movable-solid cells; never traverse static solids. Fill each visited non-solid cell to capacity in visitation order. If the entire excess cannot be placed, fail. Do not discard remainders or renormalize globally.

The resulting ledger persists until the next reconciliation. Total liquid is `h³ Σ C + ledger`.


### 4.5 Submergence, predictor and corrected coupling

**Local level for a body.** Compute the body's world AABB. Start from the column containing its centre of mass, clamped to the grid (wrapped on periodic axes). Walk outward in the four horizontal directions, in fixed −, + order of the ascending horizontal axes. In each direction select the first column whose centre lies beyond the body's AABB on that side. If that column contains active liquid, record the surface of its highest liquid run. Average the recorded surfaces. If none is found, average the surfaces of active-liquid cells touching the body through coupling faces. If still none, no local plane exists. Use this same plane for the predictor, public submergence query, geometric volume and voxel comparison volume.

**Geometric submerged volume.** Use cached marine-hydro3d geometry: plain boxes through `makeBoxHull`/`computeSubmergedProps`, spheres through `computeAnalyticSphereSubmergedProps`, and triangulated convex hulls that fit within `MaxHullVerts`, `MaxHullFaces` and `MaxFaceIndices` through `makeHullFromTris`. For capsules, rounded boxes and other hulls, use 12×12 midpoint vertical lines over the horizontal body AABB. On each line, locate the minimum of the convex SDF by 40 ternary-search iterations; if the line intersects, find its two endpoints by 40 bisections each, then clip the interval to the plane. Compound bodies sum their children in child order (overlapping children are counted separately; document this limitation). If there is no local plane, return zero volume; zero submerged volume returns the body's centre of mass as the centre. This query is not restricted to registered bodies.

**Predictor.** Before rigid integration, for each awake dynamic two-way body compute `q = ρ_f V_geom / m`. Apply the existing predictor formula
`aF = (gravityScale-q)/(1+0.5*q)`, `preDv = g*(aF-gravityScale)*H`.
When `V_geom = 0`, set `preDv` to zero explicitly. At the fluid hook remove `preDv` and add **no** explicit buoyancy.

**Corrected wrench.** For each dynamic two-way body with at least one coupled face and g ≠ 0, accumulate W = [F, τ]:
1. For every coupling face, `d` points from liquid into body. Add face pressure `ΔP = ρ_f * dot(g,d) * h/2`, force `ΔP*h²*d`, and torque `r × force`.
2. If `buoyancyCorrection`, compute `V_voxGeom` and its centre from the portions of the body's owned voxel cells lying below the same local plane. Add
   `F_b = -ρ_f*g*(V_geom-V_voxGeom)` and
   `τ_b = (c_geom-com)×(-ρ_f*g*V_geom) - (c_vox-com)×(-ρ_f*g*V_voxGeom)`.
   Use world positions relative to the centre of mass.

If `buoyancyCorrection` is false, omit both correction parts. With zero gravity or no coupled faces, W = 0. A fully submerged body still uses the local plane; if the entire domain is sealed, use the ceiling as its plane.

**Coupled solve.** Set coupled faces to the current body velocity U*. Form
`rhs = -h²/dt * div(u*) + Σ ghost pressures`, then subtract
`scatterJT(bc, M_b⁻¹ W_b, 1/(h*dt))` for each body.
Solve
`(L + Σ_b ρ_f/h * J_bᵀ M_b⁻¹ J_b) p = rhs`.
Apply the pressure gradient and ghost correction, then set
`U_b = U_b* + dt*M_b⁻¹*(ρ_f J_b p + W_b)`,
and write that final velocity to coupled faces. Pressure telemetry is kinematic; multiply wrench contributions by ρ_f as above. Other one-way solids retain prescribed velocities.

### 4.6 Components, solver acceptance and retry

Find face-connected active-liquid components with preallocated BFS. A component is sealed if none of its cells touches air.
- No sealed component: normal solve.
- Exactly one sealed component, containing all active liquid: solve as a closed system. If the coupled system has the constant-pressure null space (no dynamic coupling faces, or all registered bodies closed), check compatibility using the final right-hand side, summed in float64:
  `abs(Σ rhs[c]) <= τ * max(Σ abs(rhs[c]), h²/dt * 1 m/s)`,
  with τ = 1e-10 (f64) or 1e-5 (f32).
  If compatible, let existing CG remove the mean. If the coupled system has no constant null space, solve it with `constantNullSpace = false` and no mean removal.
- Otherwise fail: this includes a sealed component beside a free surface, even if compatible, and multiple sealed components.

Do not silently remove an incompatible right-hand side.

Projection algorithm:
1. Save intermediate fluid velocities and all body velocities. If there is no previous successful projection, or `dt/previousDt < 0.5` or `> 2`, set the warm-start pressure to zero.
2. Attempt 1: run existing `cgSolveOp` with `f.cfg.cgTol` and at most `f.cfg.cgMaxIter` iterations. If every right-hand-side entry is zero, set pressure exactly to zero instead; this also avoids CG's zero-right-hand-side early return leaving a stale warm start.
3. Apply the trial pressure to the saved intermediate velocities and body velocities. Set coupled faces to the resulting body velocities.
4. Compute maximum absolute divergence over active liquid in float64. Reject any non-finite pressure, velocity, body velocity or divergence. Accept if
   `maxDiv <= max(D_base, 32*eps(T)*max(1 m/s, U_saved)/h)`,
   where `D_base = 1e-5 s⁻¹` f64 or `1e-2 s⁻¹` f32, and U_saved is the largest absolute saved velocity.
5. On rejection, attempt 2 restores saved velocities and reruns CG from the pressure returned by attempt 1 (or from zero if that pressure is non-finite). CG recomputes its initial residual, so this is a true-residual restart.
6. On another rejection, attempt 3 restores saved velocities and solves from zero pressure.
7. If attempt 3 fails, fail the step. Store the accepted projection's `dt` for the next warm start. Count every attempt's iterations. Body impulses are applied only from the accepted trial; retries must never add gravity or body impulses more than once.

Record the recomputed relative residual `||rhs-(L+E)p||₂ / ||rhs||₂` in float64 (absolute numerator if rhs is zero). It is diagnostic; actual divergence decides acceptance. No mandatory f64 promotion or change to legacy CG.

### 4.7 Raster changes and ledger reconciliation

Compare the new solid mask with the dedicated previous free-surface mask. On the first step, previous occupancy is all non-solid, which also handles user solids and initially immersed bodies.
1. For cells becoming solid, move all their liquid into a float64 pending amount and set C = 0. Solid-to-solid transfers between bodies move no liquid. Add the ledger to pending and set ledger to zero. Record the sum of newly covered liquid in `displacedVolume`.
2. Process newly uncovered cells in increasing index. Determine a local level by walking in the four horizontal directions to the first column containing no movable-body cells; take the highest liquid-run surface among those columns. Target fraction is the portion of the uncovered cell below that level. Fill it first from positive pending liquid.
3. If the target is still unmet, take the remainder from connected liquid by BFS, traversing active-liquid cells and movable bodies, never static solids. First pass takes only surface cells (the cell above is outside, solid, or has `C <= activeThreshold`); a second pass through the same traversed list may take other liquid cells. A cell uncovered in air, or with no local liquid level, remains empty unless displaced liquid is subsequently placed there.
4. Place positive pending liquid using the BFS placement of §4.4, starting at the first newly covered cell, else the first newly uncovered cell, else the ledger anchor, else the first active-liquid cell. Fail if it cannot all be placed.
5. For negative pending liquid, remove the deficit from surface cells, scanning from highest elevation to lowest, then increasing cell index; restrict removal to cells BFS-reachable through non-solid cells and movable bodies from the same start cell. If necessary, make a second pass over other reachable liquid cells. Fail if insufficient liquid exists.
6. Store the ledger anchor as the first cell that exchanged swept volume, if any occurred during transport; otherwise retain the previous anchor.
7. At the end, every solid cell contains exactly zero liquid.

The same procedure handles first entry: an airborne body changes nothing in the liquid; when it first covers liquid cells, those cells' liquid is displaced once. Steps with no occupancy change still reconcile a nonzero ledger. Unregistering, deleting or removing a body is detected by the next occupancy comparison.

### 4.8 Walls and sleeping

When `containBodies`, apply to each registered dynamic two-way body on every non-periodic axis, ordered x, y, z. Compute its compound or convex extent using `supportLocal` rotated into world space. If the body is wider than the domain, fail. Translate it the minimum distance needed to lie inside, and set the outward linear velocity component to zero. Leave tangential and angular velocity unchanged. Do not contain kinematic or unregistered bodies. Periodic axes do not contain bodies.

Use the existing Slice 68 sleep threshold and wakeup test on the cumulative velocity change. Additionally, wake a sleeping registered body if it had no previously adjacent active liquid and now touches active liquid whose speed exceeds `w.sleepCfg.maxMovement`. Store one persistent previous-wetness Boolean per registered body.

### 4.9 Hashing and validation

When enabled, hash an enabled marker followed by config, C, previous solid mask and owner keys, raster-valid flag, ledger, ledger anchor, volume accounting, cumulative transfers, previous projection dt, last gravity, and per-body wetness. Hash nothing additional when disabled. Pre- and post-step scans check finite C, ledger, accounting and statistics; post-step scan also checks `0 <= C <= 1` and zero C in solids. Snapshots continue to refuse all Eulerian worlds.

### 4.10 Failure and rollback

- Invalid public API calls: atomic `ValueError`.
- Unsupported configuration or gravity at the start of a world step: preflight diagnostic `nfOutOfRange`, `npPreStep`, `nsEulerian`, before advancing the world. The fluid hook repeats validation for standalone and legacy-off stepping.
- Runtime failures (CFL exhaustion, sealed component, pressure failure, insufficient capacity, invalid liquid, body too large): restore the fluid state and all affected body poses and velocities to their values at entry to that fluid hook, then remove any predictor from the restored body velocities so it is not retained. Clear predictor flags.
- Add `freeSurfaceFault` to `NumericalState`, reset it at the start of a guarded world step, and let `collectStepFault` deliver it. Use field literals `freeSurface.cfl`, `freeSurface.sealed`, `freeSurface.pressure`, `freeSurface.volume`, and `freeSurface.wall`. After restoring, latch the diagnostic. Under `npStrict`, raise `NumericalError`. Under `npSkipReported` or `npLegacyOff`, stop further fluid work and return the latched diagnostic through `tryStep`; subsequent rigid substeps in that same call must also stop. Standalone fluid calls raise `NumericalError`.
- This local rollback does not undo the rigid integration that preceded the fluid hook. Whole-world recovery remains a caller-saved world copy, as in S68-9. Tests must distinguish these two properties.
- Copy backup arrays into preallocated storage; do not embed a recursive transaction backup inside itself.


## 5. Frozen acceptance gates

All physical gates below run in **both f64 and f32 through `PhysicsWorld.step()`**, except the explicitly low-level prescribed transport, projection and widget checks. Set world gravity explicitly to (0, 0, −9.81); the world's default gravity is −y. Use world substeps = 1, ρ_f = 1000, and sleep disabled except where a test needs sleeping. Unless stated, world dt = 1/60 s. For extruded grids use periodic y. To sample an exact final time, shorten only the last world step. Sum test measurements in float64.

Define volume error as
`abs((h³ Σ C + ledger) - expected) / max(expected, h³)`.
**Mass bound M:** volume error ≤ 1e-12 f64 / 1e-5 f32, every fraction finite and within [−1e-12, 1+1e-12] f64 / [−1e-6, 1+1e-6] f32, and exactly zero liquid in solid cells. Check M after every world step in every successful test.
**Projection bound P:** every accepted projection satisfies §4.6. For the nominal scenes of S70-2 through S70-8, also require `projectedDivergence <= 1e-5 s⁻¹` f64 / `1e-2 s⁻¹` f32.

| Gate | Setup and measurement | Frozen pass criteria |
| --- | --- | --- |
| **S70-1 Transport and conservation** | Low-level prescribed transport, both donor and compressive. Unit periodic domain: slab on 32×1×1 initially x∈[0.28,0.58]; sphere on 16³, radius 0.28; disk on 32×1×32, radius 0.18. Translate 100 steps over one full period along x (sphere: diagonal x,y,z). Also run sphere and disk through the periodic vortex of Note 278 for 100 forward and 100 reverse steps, dt=0.0025. Add a world-stepped 12³ periodic fill with zero gravity and uniform velocity (0.3,0,0), 30 steps. | M for all cases. Compressive final L1 error ≤ 0.5 × donor final L1 for translated sphere and translated disk. The world case remains finite and changes its liquid field. Fill/clear accounting and overlapping fills satisfy M. |
| **S70-2 Hydrostatics** | 16×2×12, h=1/16, periodic y. Flat depths 0.25, 0.265625, 0.28 m; 120 steps of 0.01 s. Repeat depth 0.265625 with gravity +z, −x, +x, +y, −y by rotating the grid dimensions. | Bottom-cell centre pressure relative error ≤ 1e-6 f64 / 1e-3 f32 against `ρ_f |g| (depth-h/2)`. Column depth change < 1e-6 h f64 / 1e-3 h f32. Max speed < 1e-6 m/s f64 / 1e-4 m/s f32. |
| **S70-3 Standing waves** | L=1 m, n=16 and 32, ny=1, h=1/n, nz=max(ceil((d+0.1875)/h),8). Depths 0.125, 0.25, 0.5 m; initial cosine amplitude 0.01 d via `setEulerianLiquidFractions`. Run 2.5 exact periods, world dt=min(0.01,0.4h). Project depth onto the cosine mode; period from first five linearly interpolated zero crossings. | At n=32, frequency error relative to `ω²=g k tanh(kd)`, k=π, ≤ 8% f64 / 10% f32 for each depth, and strictly less than at n=16. Maximum modal amplitude in [1.75,2.25] exact periods is within [0.50,1.20] of initial amplitude. |
| **S70-4 Dam break** | a=0.25 m. n=8 and 16 cells across a; grid 6n×2×3n; initial column x∈[0,a], z∈[0,2a]. Run to T=3. **T=t√(2g/a)**. Tip: in each y row take the farthest bottom cell with C>0.05, position (i+C)h; average rows and divide by a. Bulk: y-averaged column depth; scan from the right for the farthest column deeper than 0.1a and interpolate linearly between that cell centre and the next. | At both resolutions, **both** tip and bulk are within ±20% of Martin & Moyce values **2.351 at T=2** and **3.717 at T=3** (allowed ranges [1.8808,2.8212] and [2.9736,4.4604]). Both fronts at T=3 exceed their T=2 values; neither reaches the far wall. Final centre-of-mass height < initial. Total liquid energy / initial energy ≤ 1.05 f64 / 1.07 f32 at every world step, using the energy definition in the Cycle 277 prototype. |
| **S70-5 Floating and sinking** | 3D grid 20×12×24, h=1/32, all walls closed. Pool depth 0.53 m. Upright cube side 0.25 m (8 cells), centred horizontally, placed initially near floating equilibrium for density ratios 0.25, 0.5, 0.75. Run 2 s. Use ordinary dynamic bodies with rotation enabled. Separate ratio-2 cube starts centred at z=0.30 m and runs 2 s. | For each floating body, mean geometric submerged fraction over [1,2] s is within **0.08 absolute** of its density ratio, using the independent marine-hydro3d box calculation and the average surface away from the body. Vertical centre range over [1,2] s ≤ **1.5 h**; body remains in the pool. Ratio 2 ends with bottom within **1e-4 h** of the floor, without an added floor collider. Record heave period and added mass as report-only. |
| **S70-6 Entry, displacement and wave push** | Water entry, prescribed displacement and a dam pushing a floating crate; details below. | Criteria in (6a)–(6d) below. |
| **S70-7 Coupled exchange** | 16×4×16 grid, h=1/16, zero gravity. Low-level projection with a fixed coupling list representing a partially wetted box and, separately, a fully wetted box. Body initial velocity (0.3,0,−0.2), angular velocity (0,0.4,0); dt=0.005. | Body linear and angular momentum changes equal `dt*ρ_f*J*p`; summed liquid reaction impulses over those faces equal the negative. Relative errors ≤ **1e-10 f64 / 1e-4 f32**, normalized by the corresponding impulse norm. With gravity, run one world step in a flat pool with a partially submerged ratio-0.5 box: the returned total wrench equals pressure wrench plus the separately returned correction wrench, to the same tolerances. |
| **S70-8 World, walls, determinism, allocations** | 16³ closed tank, h=1/16, pool depth 0.5 m. One floating box (0.5), one sinking sphere (2), one compound floating body (0.5), one kinematic paddle oscillating in x, and one initially sleeping dynamic sphere near the downstream side. Launch an additional small dynamic sphere at a side wall at 5 m/s. Run 120 steps. | All states finite; M and P hold. Every registered dynamic body remains inside closed walls with penetration ≤ **1e-4 h**. The sleeping body wakes during the run. `worldStateHash` is identical for serial, parallel (4 workers) and repeated serial runs; repeat a 30-step version under ARC and ORC and require equal hashes. After 20 warm-up steps, 20 further steps perform **zero heap allocations** (`-d:nimAllocStats`). |
| **S70-9 Adversarial sweep and failures** | Deterministic sweep and dedicated failure cases in §5.2. | Every case is finite and satisfies M and P, or fails through the specified numerical diagnostic with the local rollback of §4.10. Nominal subset must complete successfully. |
| **S70-10 Compatibility, packaging, cost** | Disabled free-surface mode on existing Slice 66 and Slice 68 compatibility scenes; enable then disable on an otherwise empty fluid and compare the subsequent legacy run. Run registration, install and benchmark checks. | Legacy hashes bit-identical to baseline `cc3c6f1`. Generate Slice 68 two-way reference hashes from `cc3c6f1` before editing src if no stored reference exists. Snapshot save still refuses free-surface worlds. `nimble install -y` and `nimble verify_pkg` pass, including an external consumer that enables free-surface mode and steps the world. Test budgets in §5.3. |

### 5.1 S70-6 details

- **(6a) Entry.** Use the S70-5 grid, pool depth 0.53 m, and a ratio-0.5 cube released from rest with its bottom at **0.70 m**. At each world step before the first coupling face, velocity change divided by dt equals g within relative error **1e-6 f64 / 1e-4 f32**. Record body-bottom elevation at first coupling and at first geometric contact with the initial surface; the absolute difference between those elevations is ≤ **1.5 h**. Both events must occur within 1 s.
- **(6b) Prescribed submerged motion.** Use a 24×16×24 grid, h=1/32. Create a kinematic 0.25 m cube centred at (0.30, 0.25, 0.22) m, then fill a pool to 0.50 m through the world wrapper. Move the cube at +0.2 m/s in x for 0.4 s. In separate runs move it upward and downward at 0.2 m/s for 0.3 s. Require M and no liquid in solids. Missing liquid, defined as `Σ(1-C)` over non-solid cells whose upper face is at least 2h below the initial surface, must remain ≤ **1.0 cell volume** after the first step and at every later step. This is a tolerance for the small pockets seen in Note 278, not permission for volume loss.
- **(6c) Level rise.** On the same 24×16×24 grid, start with pool depth 0.40 m and a kinematic cube of side 0.25 m whose bottom is at 0.55 m. Lower it at 0.25 m/s for 1.0 s, then stop it and run 2.0 s. Average the liquid depth of columns whose centres are at least h horizontally outside the cube's footprint. Compare its change with `V_geom / A_free`, where `A_free` is the domain horizontal area minus the cube footprint (0.5625−0.0625 m²). The absolute difference must be ≤ **max(10% of the expected rise, 0.25 h)**.
- **(6d) Dam-driven floating crate.** Use 48×8×16, h=1/32. Set liquid depth to 0.40 m for x<0.375 m and 0.20 m elsewhere. Place a ratio-0.5 box of size 0.125×0.125×0.125 m at x=0.75 m, with its bottom at 0.20−0.0625 m. Run 0.6 s. In a control world, use a uniform 0.20 m pool and the same crate. The dam-driven crate must move downstream by **more than 1 h relative to the control**, and must touch liquid during the run.

### 5.2 S70-9 sweep

For each precision, run 48 cases indexed by k=0..47, each for 20 world steps. Construct a closed grid of n³ cells:
- resolution n: [8, 12, 16][k mod 3], domain side 1 m;
- density ratio: [0.05, 0.5, 2, 20][(k div 3) mod 4];
- fill: [0, 0.0001, 0.5, 0.98, 1][(k + k div 12) mod 5];
- world dt: [1/240, 1/60, 1/15][(k + 2*(k div 4)) mod 3];
- initial body speed: [0, 1, 5][(k div 2 + k) mod 3] m/s, directed +x;
- surface: flat for even k; for odd k initialize a linear slope while preserving the requested total fill, using `setEulerianLiquidFractions`;
- body placement: [(surface crossing), (against +x wall), (underwater)][(k div 5) mod 3];
- body diameter: 3h, except every eighth case use 0.5h.

Add 12 nominal cases per precision: each of the four density ratios at n=12, fill 0.5, flat surface, and initial speeds 0, 0.5 and 1 m/s; dt=1/60, 20 steps. All nominal cases must finish without error. For the 48-case sweep, at least 36 of 48 cases per precision must complete successfully; a graceful failure is permitted for the remainder, but never a crash, non-finite successful state, or silent volume loss. Print the case index and outcome for every failure.

Dedicated cases, both precisions:
1. Two compartments separated by a one-cell static wall: left compartment completely filled to the ceiling, right compartment half filled. Expect `freeSurface.sealed`.
2. A completely filled 8³ closed domain with no body, and a domain with fill 0.98 whose active top layer touches the ceiling: both complete 10 steps and satisfy M.
3. A completely filled domain containing a kinematic body moving into the liquid: expect a numerical failure, with no loss accepted as success.
4. Dam break with `maxSubsteps=1` and world dt=0.1 s, after one initial step: expect `freeSurface.cfl`. A separate nontrivial dam step with `cgMaxIter=1`: expect `freeSurface.pressure`. Verify local fluid rollback for both using standalone `stepEulerian`.
5. Reject invalid fills and configs, open boundaries, periodic gravity axis, diagonal gravity, viscosity, smoke and vorticity; verify that rejected API calls leave the world hash unchanged.
6. Register a body before enabling and, in a second world, after enabling; run 20 steps and require identical hashes. Unregister and delete bodies and verify M on the following step.
7. Launch a body through each of the six closed walls separately at 5 m/s in an otherwise empty enabled fluid; verify containment. Repeat on a periodic horizontal axis and verify that the body is not stopped by that side.

For failure cases, compare the fluid's persistent state before and after the failed fluid operation by using a standalone `stepEulerian` where the case permits it. For world cases, save a copy before stepping; after failure, restore that copy and verify identical hash and a successful subsequent step after correcting the cause.

### 5.3 Test files and parallel-runner registration

Use shared helper `tests/slice70_free_surface_gates.nim` (not named `test_*`) and four auto-discovered files:

| File | unittest cases | `tests/expected_ok.tsv` |
| --- | --- | ---: |
| `tests/test_slice70_free_surface.nim` (f64) | S70-1 … S70-7, one test per gate | 7 |
| `tests/test_slice70_free_surface32.nim` (f32) | S70-1 … S70-7, one test per gate | 7 |
| `tests/test_slice70_free_surface_world.nim` (f64 and f32) | S70-8 serial/parallel/repeat; S70-8 allocations; S70-10 compatibility and snapshots | 3 |
| `tests/test_slice70_free_surface_sweep.nim` (f64 and f32) | S70-9 sweep f64; S70-9 sweep f32; S70-9 dedicated failures f64; S70-9 dedicated failures f32 | 4 |

- The runner automatically discovers `tests/test_*.nim`; no central source list is needed. Commit a sidecar `tests/test_slice70_*.nims` for each file containing `switch("opt", "speed")`; add `switch("define", "nimAllocStats")` only to the world file. Keep default runtime checks and traces. Stage the new files so the tracked-.nims check sees them.
- Update T69-0 in `tests/test_slice69_test_budget.nim`: tracked .nims count **45 → 49**, by adding the four files through a separate `slice70Optimized` list while retaining the historical 27/18 assertions. Update `alloc` count only if that assertion counts the new allocation-instrumented file; the world file adds one, so account for it explicitly. Search other tests for hardcoded counts of 83 test files and update only inventory expectations.
- Manually append the 21 expected OK counts above to `tests/expected_ok.tsv`, preserving all existing rows. The runner reports unregistered files as non-failing `fsNew`, so omitting this manual registration would weaken the gate. Expected full suite: **87 files, at least 1084 OK**, assuming the 83-file / 1063-OK Slice 69 baseline.
- Add the four measured file times to `tests/timings_seed.tsv` for scheduling. No sharding initially; do not change `tests/shards.json` unless a file exceeds budget.
- Run `nimble test --only:test_slice70`, then the full `nimble test -j:8 --budget:strict`. Update time budgets only through a successful fresh full incremental default run at 8 workers with `nimble test -j:8 --budget:strict --update-time-budget`. If the first run is cold because shared engine files changed, record that cold run separately and perform the required warm full run.
- Budget: each new file ≤ **120 s**, target ≤ **60 s**; sum of the four new files ≤ **240 s**. Full suite target ≤ **600 s**, strict limit **660 s**, baseline **501.642 s**. If a new file is too slow, split it into additional registered files and update inventory counts; do not weaken thresholds.
- ARC/ORC check: compile and run the world test with `--mm:arc` and `--mm:orc` through the runner's `--flags` option, selecting only that file. Print the deterministic 30-step hashes and compare them externally.

## 6. Example and benchmark

- **Example:** `examples/eulerian_free_surface_tank.nim`. Build a 24×16×24 closed tank, h=1/24 m, gravity −z, pool depth 0.5 m, with two boxes (density ratios 0.5 and 2) and one floating sphere (0.25). Advance 120 world steps at 1/60 s; every 10 steps print time, liquid volume, ledger, body heights and pressure retries. Exit nonzero if any value is non-finite or M fails. A command-line argument `--dam` instead creates a dam-break column and runs the same output loop.
- **Benchmark:** add `eulerian_free_surface_32` to `benchmarks/bench_suite.nim`, beside `eulerian_two_way_32`, and register it in the same precision/selection paths. Grid 32³, h=1/32 m, closed walls; initial surface `z=0.5+0.03*cos(π*x)` m. Three coupled spheres of radius 0.1 m, density ratios 0.5, 1 and 2, centred at x={0.25,0.5,0.75}, y=0.5, z={0.5,0.5,0.7}. World dt=1/60 s. Use the harness's warm-up and timing conventions, with 3 warm-up and 10 measured steps if the harness allows explicit counts; otherwise use its existing defaults and record them. Run f64 and f32, serial. Report ms/step, fluid substeps, CG iterations, retries, allocations and hashes alongside `eulerian_two_way_32` on the same build. Performance is recorded, not gated to a fixed speed.

## 7. Cartograph plan

`.cartograph/departments` and `.cartograph/library` are linked. The only department is woodworking. Searched the library again for VOF, volume fraction, free surface, ghost fluid, conservative flux and level set; no existing widget implements this transport. The six installed widgets below are identical to their library sources.

### 7.1 Reuse

| Widget | Verified signatures and use |
| --- | --- |
| `universal-mac-grid-poisson3d-nim` **1.1.0 → 1.2.0** | `applyPoisson(g, mask, x, y)`; `divergenceMac(g, h, u, v, w, divOut)`; `cgSolveOp(g, mask, rhs, x, tol, maxIter, s, op)`; `subtractGradientMac(g, mask, h, scale, p, u, v, w)`. Add the helpers below. |
| `universal-rigid-face-coupling-nim` **1.0.0**, unchanged | `addFace(bc, cell, axis, sign, r)`, `clearFaces(bc)`, `faceVelocity(f, vel)`, `gatherWrench(bc, p)`, `applyInvMass(bc, wrench)`, `scatterJT(bc, u, scale, y)`, `applyLowRank(bc, p, scale, y)`, `closedSurfaceResidual(bc)`. |
| `universal-marine-hydro3d-nim` **1.0.0**, unchanged | `makeBoxHull(hx, hy, hz)`, `makeHullFromTris(verts, tris)`, `computeSubmergedProps(hullLocal, q, pos, nPlane, dPlane, s)`, `computeAnalyticSphereSubmergedProps(center, radius, nPlane, dPlane)`, `combineSubmergedProps(a, b)`. Plane is `dot(nPlane,x) <= dPlane`. Cache hulls and scratch per fluid. Also independent test oracle. |
| `universal-finite-check-nim` **1.1.0**, unchanged | `isFiniteBits(x)`, `allFinite(xs)`, `firstBad(xs)`, through existing validation. |
| `universal-fp-state-hash-nim` **1.0.0** | Not directly required; extend existing `hashEulerianFluid` and its `StateHasher`. |
| `universal-union-find-nim` **1.0.0** | Not installed for this slice. Use the already required preallocated BFS for components and redistribution; avoids another dependency and the allocating `connectedComponents`. |

Poisson 1.2.0 additions (all generic `T: SomeFloat`, no allocations):
```nim
proc addGhostPressureRhs*[T: SomeFloat](g: GridDims; mask: openArray[uint8];
    gx, gy, gz: openArray[T]; rhs: var openArray[T])
proc subtractGradientMacGhost*[T: SomeFloat](g: GridDims; mask: openArray[uint8];
    h, scale: T; p: openArray[T]; gx, gy, gz: openArray[T];
    u, v, w: var openArray[T])
proc maxAbsDivergenceChecked*[T: SomeFloat](g: GridDims; mask: openArray[uint8];
    h: T; u, v, w: openArray[T]): float64
proc trueResidualOp*[T: SomeFloat; Op](g: GridDims; mask: openArray[uint8];
    rhs, x: openArray[T]; scratch: var openArray[T]; op: var Op): float64
```
The first two visit each unique liquid–air face with the same indexing as `subtractGradientMac`; `subtractGradientMacGhost` first calls the unchanged existing gradient routine. Zero ghost arrays must reproduce the existing gradient. The checked divergence returns infinity for any non-finite fluid value. For a pure Neumann solve, `trueResidualOp` removes the same mean from rhs as the existing solver, respecting `constantNullSpace`. Existing procedures remain bit-identical.

### 7.2 Extract `universal-vof-transport3d-nim` 1.0.0

Create with `cartograph create vof-transport3d --domain universal --language nim`. Source module: `cg/universal_vof_transport3d_nim/src/vof_transport3d_lib.nim`. Pure generic Nim; import no engine module and no other widget. Use the MAC indexing documented by the Poisson widget, without importing it.

```nim
type
  VofGrid3D* = object
    nx*, ny*, nz*: int
    periodic*: array[3, bool]
  VofScheme* = enum
    vsDonorCell, vsCompressive
  VofStatus* = enum
    vsOk, vsInvalidInput, vsNoCapacity, vsBoundsError
  VofSweptFace*[T: SomeFloat] = object
    cell*: int32
    inwardVelocity*: T       ## positive: solid moves into this cell
  VofReport* = object
    status*: VofStatus
    redistributed*: float64  ## m^3
  VofScratch3D*[T: SomeFloat] = object ## private preallocated storage

proc initVofScratch3D*[T: SomeFloat](g: VofGrid3D): VofScratch3D[T]
proc transportVof3D*[T: SomeFloat](g: VofGrid3D; h, dt: T;
    u, v, w: openArray[T]; solid: openArray[uint8]; C: var openArray[T];
    ledger: var float64; swept: openArray[VofSweptFace[T]];
    scheme: VofScheme; s: var VofScratch3D[T]): VofReport
proc placeVof3D*[T: SomeFloat](g: VofGrid3D; solid: openArray[uint8];
    C: var openArray[T]; start: int; amount: T; s: var VofScratch3D[T]): T
```
`solid`: 0 free, 1 static solid, 2 movable solid. `ledger` is signed m³. `placeVof3D` takes and returns cell-fraction units. Transport implements §4.4 and returns a status instead of raising; the caller owns rollback on failure. Replace the ellipsis in `VofScratch3D` with private preallocated arrays. Validate dimensions, lengths, finite inputs and input fractions before mutation.

Engine imports this widget directly from `cg/`; world rasterization, body selection and reconciliation policy remain in the engine.

**Widget validation plan:**
1. f64 and f32: zero velocity preserves every fraction exactly; uniform full and empty fields remain unchanged; closed walls, static solids and periodic seams.
2. Repeat S70-1 slab, sphere, disk and reversed-vortex tests with the same M and compression thresholds.
3. Swept faces: advancing and retreating solid exchange liquid with the ledger; verify both signs and total conservation. Include receiver overflow and donor exhaustion.
4. Invalid inputs leave data unchanged. Insufficient capacity returns `vsNoCapacity`.
5. Repeat runs give bit-identical output; after initialization, 20 transports allocate zero times. Run under ARC and ORC.
6. Provide an offline `examples/` program. Compile widget tests and example from a temporary copied widget directory with no engine path, proving independence.
7. Run `cartograph validate cg/universal_vof_transport3d_nim`, then `cartograph checkin cg/universal_vof_transport3d_nim --reason "..." --no-publish`. For Poisson changes use `--bump minor --no-publish`. Compare installed and library sources afterward.
8. Update the Slice 39 packaging ledger: add `universal_vof_transport3d_nim` to `ExpectedActiveSrc`; change total widgets **55 → 56** and active source widgets **53 → 54**, plus the existing benchmark and tools widgets. Update the test title accordingly. No publish, deployment, release or merge.

## 8. Cycle 279 build order

1. Save any needed legacy compatibility hashes from the baseline; confirm Cartograph links and repeat the widget search.
2. Add and validate Poisson 1.2.0 helpers and the VOF widget; check in locally with `--no-publish`.
3. Add state, API, classification and liquid-only world stepping; get S70-1 through S70-4 passing early.
4. Add body displacement, corrected coupling, walls, hashing and failure handling; run S70-5 through S70-9.
5. Register tests, add example and benchmark, run selected and full parallel tests, and verify packaging.
6. Write Note 280, update the vault and cycle state, and commit locally according to the build wake's instructions.

If the build runs short, keep the full fluid path and at least the S70-1, S70-2, S70-4, S70-5, S70-8 and S70-9 gates, but do not mark the slice complete or commit a red suite until every frozen gate passes. Do not reduce thresholds to accommodate an implementation defect; record any proposed specification change explicitly.

## 9. Questions closed or deferred

- OQ-S70-1: closed — adaptive ghost pressure.
- OQ-S70-2: closed — corrected buoyancy, §4.5.
- OQ-S70-3: closed for the first build — strategy 3 and signed ledger, §4.7; small underwater pockets remain a later refinement.
- OQ-S70-4: closed — sealed-component policy, §4.6.
- OQ-S70-5: closed — post-integration convex-support containment.
- OQ-S70-6: closed — verified Martin & Moyce normalization and data.
- OQ-S70-7: closed — time-step-aware warm start and divergence-based retries, §4.6.
