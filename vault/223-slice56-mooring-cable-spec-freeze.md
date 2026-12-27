# Note 223 — Cycle 222 (Slot 2, Build Slice 56 Pre-Flight Spec Freeze): 3D Dynamic Mooring Lines & Subsea Cable Dynamics — Frozen Widget/World API, Added-Mass & Friction Decisions, f32 Precision Floor, Invariant Gates & Adversarial Sweeps

- **Cycle:** 222 (Slot 2 — Research/synthesis/vault wake, final pre-build wake; upcoming Build Slice 56, EVEN = Creative Physics Exploration, built at Cycle 223)
- **Date:** 2026-12-26
- **Prior notes:** Note 221 (Cycle 220, Slot 0: topic, draft API, draft gates S56-1..S56-12), Note 222 (Cycle 221, Slot 1: verified elastic catenary, f64 XPBD prototype, world-coupling audit)
- **Scratch evidence (committed under `vault/prototypes/`):** `cycle222_mooring_spec_freeze_proto.nim` + `cycle222_mooring_spec_freeze_proto_output.txt`, `cycle222_focused_probe_b.nim` + `cycle222_focused_probe_b_output.txt`. Standalone Nim, no engine imports, ARC and ORC. Nothing under `src/`, `tests/` or `.cartograph/` changed.
- **Status:** Slice 56 spec **FROZEN** for the Cycle 223 build.

---

## 1. Sources used this cycle

Re-fetched and read this cycle (no new numeric constants were taken from them beyond what is quoted):

1. **MoorDyn documentation, "Input Files"** — https://moordyn.readthedocs.io/en/latest/inputs.html. Line-type columns: `Diam` "volume-equivalent diameter", `MassDen`, `EA`, `BA/-zeta`, `Can` "transverse added mass coefficient (with respect to line displacement)", `Cat` "tangential added mass coefficient", `Cdn` "transverse drag coefficient (with respect to frontal area, d\*l)", `Cdt` "tangential drag coefficient (with respect to surface area, π\*d\*l)". The example nylon row is `nylon 0.124 13.76 2515288.0 -0.8 1.0 0.0 1.6 0.05` (used as the light-synthetic test line below). Point properties carry `M` "node mass in the case of clump weights (kg)" and `V` "node displacement in the case of floats (m^3)". Solver options list `kBot` (3.0e6 Pa/m) and `cBot` (3.0e5 Pa-s/m) bottom stiffness/damping, i.e. MoorDyn uses a **penalty** seabed; Slice 56 instead uses positional projection (consistent with the engine's XPBD contacts).
2. **MoorDyn documentation, "Model Structure"** — https://moordyn.readthedocs.io/en/latest/structure.html. Node loads are stored separately as weight `W`, transverse drag `Dp`, axial drag `Dq`, transverse added-mass forcing `Ap` and bottom contact `B`; each node has a 3×3 "mass+added mass" matrix `M`. Node tangent = average of adjacent segment tangents. Free Points "can also represent a clump weight or float" when given mass or volume.
3. **Morison slender-body loading**, "3. Loads on Slender Bodies", *Ocean Hydrodynamics for Engineers* (RWU Pressbooks) — https://rwu.pressbooks.pub/oceanhydro/chapter/loads-on-slender-bodies/. Quadratic drag plus inertia term; added mass "alters the acceleration of the body and changes the system's inertia".
4. Carried from Notes 221/222 (already verified there): Hall & Goupee (2015) lumped-mass model; MAP++ theory and OrcaFlex analytic catenary; MIT OCW 2.019 Lecture 13; Housner et al. (2022) seabed friction; Macklin et al. (2016) XPBD.

---

## 2. Slot 2 prototype results (computed)

### 2.1 Suspended elastic catenary, f64 vs f32 (`cycle222_mooring_spec_freeze_proto`, ends (−60,0,0)/(60,15,0), L = 150 m, w = 500 N/m, EA = 1e8 N, 4 substeps, iters = 4N, velocity damping 0.01, 120 s)

| N | f64 RMS/sag | f64 last-seg tension rel. err | f64 vmax | f32 RMS/sag | f32 last-seg tension rel. err | f32 vmax |
|---|---|---|---|---|---|---|
| 8 | 0.42123% | −1.62e-3 | 4.5e-11 | 0.43259% | −2.11e-3 | 5.8e-3 |
| 16 | 0.10573% | −3.80e-4 | 5.0e-11 | 0.10655% | −2.55e-4 | 1.9e-2 |
| 32 | 0.02679% | −9.25e-5 | 3.8e-11 | 0.08789% | 3.51e-3 | 2.3e-2 |
| 64 | 0.00676% | −2.34e-5 | 1.0e-10 | 0.05040% | 1.41e-3 | 2.2e-2 |
| 128 | 0.00171% | −6.44e-6 | 9.6e-11 | 0.07830% | 5.03e-3 | 3.1e-2 |

f64 reproduces Note 222 (order ≈ 2). **f32 does not converge past N ≈ 16–32**: the RMS error stalls at ≈ 0.05–0.09% of sag and the line never settles (vmax ≈ 0.01–0.03 m/s). Focused probe B confirmed the floor is not a settling-time or damping artefact: after 120 s, f32 RMS/sag = 0.12884% (N=32), 0.07385% (N=64), 0.11468% (N=128) at vd = 0.01, with late-window max speed 0.03–0.07 m/s; f64 at the same settings gives 0.03926%, 0.00990%, 0.00250% with vmax ≈ 1e-10. (Probe B's vd = 0.05 runs left a residual speed ≈ 1e-3 even in f64 and slightly worse RMS, so settling runs use vd = 0.01 or hydrodynamic drag.)

**Cause (diagnosis, not separately instrumented):** positions are stored in world coordinates. At |x| ≈ 60 m the f32 ulp is 2^-17 ≈ 7.6e-6 m; a constraint correction smaller than half an ulp is lost when added to the position, leaving a force residual that keeps nodes jittering. **Decision:** the widget stores node positions, previous positions and end targets **relative to a per-line reference point** `origin` (the anchor position at creation), in `T`. The engine adapter converts world ↔ line-local at the boundary. The f32 floor must be re-measured in the build; until then f32 gates use the loose tolerances in §6.

### 2.2 Iteration budget (4 substeps, RMS/sag)

| N | EA | it = N | it = 2N | it = 4N | it = 8N |
|---|---|---|---|---|---|
| 16 | 1e6 | 0.1016% | 0.1016% | 0.1016% | 0.1016% |
| 16 | 1e10 | 0.1066% | 0.1061% | 0.1058% | 0.1058% |
| 32 | 1e8 | 0.0268% | 0.0268% | 0.0268% | 0.0268% |
| 32 | 1e10 | 0.0289% | 0.0277% | 0.0271% | 0.0269% |
| 64 | 1e8 | 0.0068% | 0.0068% | 0.0068% | 0.0068% |
| 64 | 1e10 | 0.0115% | 0.0089% | 0.0076% | 0.0071% |

(f64.) Gauss–Seidel needs more sweeps for stiff lines at large N, but the deficit shrinks with iterations. **Decision:** default `iterations = max(8, 4 * nSegments)` per substep, red-black order, user-overridable per line. In f32, extra iterations made stiff cases worse (N=32, EA=1e10: 0.1802% at N iters → 0.6404% at 8N), consistent with the precision floor in §2.1.

### 2.3 Submerged weight and partial submergence (vertical line, top fixed, bottom free, L = 50 m, N = 20, w = 500 N/m)

| case | f64 top-segment tension | expected | f32 top-segment tension |
|---|---|---|---|
| dry | 24,375.000 N | w(L − l0/2) = 24,375.000 N | 24,393.082 N |
| submerged, d = 0.1 m, ρ = 1025 | 20,525.030 N | 20,525.030 N | 20,519.256 N |
| buoyant, d = 0.3 m | 0 (slack), bottom rises to y = −29.35 m and keeps moving (vmax 0.33) | not a tension state | 0 (slack) |
| partial, top at +10 m | 21,177.939 N | 21,276.657 N from nodal buoyancy | 21,133.424 N |

Fully submerged heavy line matches exactly in f64. The buoyant line correctly goes slack and floats up (tension-only: no compressive support), so buoyant-line gates check **zero tension and upward motion**, not a tension value. The partial-submergence estimate differs by 0.46% because the expected value used the node's own submergence fraction while the segment tension depends on the submerged length of that segment; the gate compares against the submerged length integrated along the line (§6, S56-4).

### 2.4 Morison drag in steady current (suspended line, N = 32, d = 0.1 m, Cdn = 1.6, Cdt = 0.05, current +x)

| U (m/s) | f64 total drag x (N) | f64 support reaction x (N) | lowest node x | f32 drag x | f32 reaction x |
|---|---|---|---|---|---|
| 0.5 | 833.10 | −833.13 | −5.283 | 844.57 | −776.92 |
| 1.0 | 3334.17 | −3334.16 | −4.869 | 3366.50 | −3372.59 |
| 2.0 | 13312.21 | −13312.10 | 1.338 | 13271.87 | −13164.77 |

f64 horizontal equilibrium (drag = −support reaction) holds to ≤ 0.004%; deflection grows with U; no compressive multipliers. f32 balance holds to ≈ 1–8% and the line keeps vmax ≈ 0.02–0.04 m/s (precision floor).

### 2.5 Added mass: anisotropic vs isotropic (focused probe B, taut horizontal line, L = 100 m, N = 32, EA = 2.515288e6 N, d = 0.124 m, ρV = 12.378 kg/m, Can = 1, Cat = 0.5, f64)

| m' (kg/m) | mode | transverse period (s) | string theory | ratio | axial period (s) | fixed–fixed theory 2L/√(EA/m_ax) | ratio |
|---|---|---|---|---|---|---|---|
| 49.513 (4ρV) | none | 6.21513 | 6.27451 | 0.9905 | 0.87030 | 0.88735 | 0.9808 |
| 49.513 | isotropic (m + ρV·Can) | 6.94871 | 7.01511 | 0.9905 | 0.97290 | 0.99209 | 0.9807 |
| 49.513 | anisotropic | 6.94871 | 7.01511 | 0.9905 | 0.92300 | 0.94118 | 0.9807 |
| 11.140 (0.9ρV) | none | 2.94811 | 2.97626 | 0.9905 | 0.41281 | 0.42091 | 0.9808 |
| 11.140 | isotropic | 4.28350 | 4.32441 | 0.9905 | 0.59983 | 0.61156 | 0.9808 |
| 11.140 | anisotropic | 4.28350 | 4.32441 | 0.9905 | 0.51490 | 0.52496 | 0.9808 |

Each mode matches the analytic period for its own directional mass within 1% (transverse) and 2% (axial). For the light line the isotropic approximation lengthens the axial period from 0.51490 s to 0.59983 s (**+16.5%**) relative to the anisotropic model, because it puts normal added mass on axial motion. Transverse periods are identical for isotropic and anisotropic. f32 transverse periods agree with f64 within ≈ 1.3%; the f32 axial probe recorded 0 crossings (the quarter-node axial displacement stayed below the zero-crossing detection because of f32 noise), so f32 axial periods are **not measured**. **Decision:** v1 uses the **anisotropic** nodal mass M = m·I + ρV·Cat·(q̂q̂ᵀ) + ρV·Can·(I − q̂q̂ᵀ), applied as M⁻¹v through the node tangent; the constraint uses n̂ᵀM⁻¹n̂.

### 2.6 Seabed friction split under uniform pull (focused probe B, straight line lying on seabed, both ends free, L = 50 m, N = 25, uniform nodal force, 5 s)

| μ_axial | μ_trans | pull | F = 0.9·μ·W | F = 1.1·μ·W |
|---|---|---|---|---|
| 0.3 | 0.3 | axial / trans | 0 / 0 | 3.682 / 3.682 m |
| 0.1 | 0.6 | axial | 0 | 1.227 m |
| 0.1 | 0.6 | trans | 0 | 7.364 m |
| 0.6 | 0.1 | axial | 0 | 7.364 m |
| 0.6 | 0.1 | trans | 0 | 1.227 m |

No motion below the directional Coulomb limit, sliding above it, and the axial/transverse coefficients act independently (f64). f32 shows the same stick/slip threshold with slightly different slide distances. (The first prototype pulled only the free end: axial end-pull only stretched the line by ≈ 0.01 m and transverse end-pull moved the end locally, so end-pull is **not** a valid friction gate; use uniform nodal pull.)

### 2.7 Clump weight (suspended line, N = 32, 2000 kg at the middle node)
Mid node drops from the unweighted low point to y = −34.4125 m with a tangent kink of 31.146° at the clump; vmax 7e-11 (f64). Extra nodal mass/volume is a trivial extension of the lumped model. **Decision:** clump weights and inline buoys are **in v1** as optional per-node extra mass and extra displaced volume.

### 2.8 ARC vs ORC
Spec-freeze prototype: ARC and ORC outputs identical (`cmp` equal). Focused probe B: ARC and ORC outputs identical.

---

## 3. Frozen widget API — NEW `universal-mooring-cable3d-nim` v1.0.0

Generic `T: SomeFloat`, 3D, y-up, Nim stdlib only (no dependency on the marine widget). Node coordinates are **line-local** (§2.1).

```nim
type
  MoorVec3*[T: SomeFloat] = object
    x*, y*, z*: T

  MoorAddedMassMode* = enum mamAnisotropic, mamIsotropicNormal   # default mamAnisotropic

  MoorLineType*[T: SomeFloat] = object
    diameter*: T            # volume-equivalent diameter (m)
    massPerLen*: T          # dry mass per unstretched length (kg/m)
    volumePerLen*: T        # displaced volume per unstretched length (m^2); 0 => pi*d^2/4
    ea*: T                  # axial stiffness (N), > 0
    dampingBA*: T           # >= 0: BA (N s); < 0: -zeta segment damping ratio
    cdNormal*, cdAxial*: T  # Cdn on frontal area d*l; Cdt on surface area pi*d*l
    caNormal*, caAxial*: T  # Can, Cat
    seabedMuAxial*, seabedMuTransverse*: T
    addedMassMode*: MoorAddedMassMode

  MoorEndKind* = enum meFixed, meBody

  MoorEnd*[T: SomeFloat] = object
    kind*: MoorEndKind
    bodyIndex*: int32       # adapter maps BodyHandle -> dense index
    localAnchor*: MoorVec3[T]
    target*: MoorVec3[T]    # line-local end position (fixed end, or body anchor this substep)
    tension*: MoorVec3[T]   # force exerted by the line on the end (N), last substep

  MoorEnv*[T: SomeFloat] = object
    waterY*, rho*, g*: T
    seabedY*: T             # = waterY - depth for a flat seabed
    seabedEnabled*: bool
    current*: MoorVec3[T]   # steady uniform current added to wave velocity

  MoorFluidSample*[T: SomeFloat] = object
    u*, duDt*: MoorVec3[T]
    eta*: T

  MoorFluidFn*[T: SomeFloat] = proc (pWorld: MoorVec3[T]; t: T): MoorFluidSample[T] {.noSideEffect, gcsafe.}

  MoorLine*[T: SomeFloat] = object
    lineType*: MoorLineType[T]
    nSegments*: int
    unstretchedLength*: T
    l0*: T
    origin*: MoorVec3[T]                 # world position of line-local origin
    pos*, prevPos*, vel*: seq[MoorVec3[T]]   # line-local
    mass*, extraMass*, extraVol*: seq[T]     # per node
    tangent*: seq[MoorVec3[T]]
    tensionLambda*: seq[T]               # per segment, >= 0; tension = tensionLambda / h^2
    endA*, endB*: MoorEnd[T]
    lambdaEndA*, lambdaEndB*: MoorVec3[T]
    iterations*: int                     # default max(8, 4*nSegments)
    active*: bool

proc defaultMoorLineType*[T: SomeFloat](): MoorLineType[T]
proc initMoorLine*[T: SomeFloat](lt: MoorLineType[T]; nSegments: int; length: T;
  anchorWorld, fairleadWorld: MoorVec3[T]; env: MoorEnv[T]): MoorLine[T]
  ## allocates all seqs once; initial shape from the elastic catenary (seabed touchdown if applicable),
  ## straight/slack profile if the catenary solve fails
proc setMoorNodeAttachment*[T: SomeFloat](line: var MoorLine[T]; node: int; extraMass, extraVol: T)
proc elasticCatenaryPoint*[T: SomeFloat](H, Va, w, ea, s: T): tuple[x, z: T]
proc solveFreeHangingCatenary*[T: SomeFloat](w, ea, length, spanX, spanZ: T): tuple[h, va: T, ok: bool]
  ## damped Newton with backtracking (plain Newton diverged, Note 222 §4)
proc solveSeabedCatenary*[T: SomeFloat](w, ea, length, fairleadHeight, span: T):
  tuple[h, suspended, laid: T, liftedOff, ok: bool]   # bisection on H(X), monotone
proc predictMoorNodes*[T: SomeFloat](line: var MoorLine[T]; env: MoorEnv[T];
  fluid: MoorFluidFn[T]; t, h: T; gravity: MoorVec3[T])
proc solveMoorSegment*[T: SomeFloat](line: var MoorLine[T]; e: int; h: T)
proc solveMoorSeabed*[T: SomeFloat](line: var MoorLine[T]; env: MoorEnv[T]; k: int)
proc solveMoorEnd*[T: SomeFloat](line: var MoorLine[T]; endB: bool; h: T): MoorVec3[T]
  ## returns the line-local correction the caller must apply to a body end (zero for fixed ends)
proc updateMoorVelocities*[T: SomeFloat](line: var MoorLine[T]; h: T)
proc segmentTension*[T: SomeFloat](line: MoorLine[T]; e: int; h: T): T
proc nodeWorldPos*[T: SomeFloat](line: MoorLine[T]; k: int): MoorVec3[T]
```

Frozen model rules:
1. **Segment constraint:** C = |x_b − x_a| − l0, α = l0/EA, XPBD damping per Note 222 §6.1 with β = BA/l0 (or β = ζ√(EA·m') when dampingBA < 0). Accumulate a **non-negative** tension multiplier: τ ← max(0, τ − Δλ_raw) with the Note 222 sign convention; tension = τ/h². Slack segments carry exactly 0.
2. **Mass:** dry lumped nodal mass (half at ends) + extraMass. Added mass anisotropic by default (§2.5), scaled by submerged fraction.
3. **Loads (explicit, in prediction):** dry weight; buoyancy ρ·(V_k + extraVol)·s_k·g upward; Morison normal/axial drag on v_r = u_wave + current − v_k with MoorDyn area conventions; fluid inertia ρV_k(1 + C_a) u̇ split normal/axial. Partial submergence s_k = clamp(½ + (waterY + η − y_k)/d, 0, 1).
4. **Fluid inertia time:** sample at substep-start time t (see §4).
5. **Seabed:** positional projection y ≥ seabedY + d/2, positional Coulomb friction split into axial/transverse using the seabed-projected node tangent (§2.6).
6. **Ends:** fixed ends are pinned in line-local coordinates; body ends are solved by the adapter (§4). Both ends may be bodies.
7. **Memory:** all seqs sized in `initMoorLine`; no allocation during stepping.
8. **Root finding** lives inside the widget (no Cartograph root solver exists).

---

## 4. Frozen world integration (real `step()` API)

Verified line numbers in `src/nim_physics/dynamics/world.nim` (6,646 LOC) this cycle:

- NEW thin adapter `src/nim_physics/fields/mooring.nim` imports `cg/universal_mooring_cable3d_nim/src/mooring_cable3d_lib` and `cg/universal_marine_hydro3d_nim/src/marine_hydro3d_lib`; `PhysicsWorld[T]` gains `mooringSystem*: MooringSystem[T]`; `src/nim_physics.nim` imports/exports the adapter.
- `MooringSystem[T]`: `lines: seq[MoorLine[T]]`, `endBodies: seq[(BodyHandle, BodyHandle)]`, `env: MoorEnv[T]`, `time: T`, `useMarineEnv: bool`. `isActive` = any active line.
- Public API: `addMooringLine*(w, lt, nSegments, length, endA, endB): int32` (each end is `moorFixed(pos)` or `moorBody(body, localAnchor)`), `setMooringNodeAttachment*`, `mooringFairleadTension*`, `mooringSegmentTension*`, `mooringNodePositions*` (world coordinates), `setMooringCurrent*`, `setMooringEnvironment*`.
- **Step placement:** `stepMooringSubstep(w, h)` is called from `stepPostSolveSubsystemsSubstep` (L5894–5899) right after `stepCosseratRodsSubstep`. That helper is reached by Kernel 1 `runSerialSubsteps` (L6094) and Kernel 2 team path (L6601). Kernel 3 (island-parallel) never runs post-solve subsystems because `canRunIslandParallel` (L5901) is false when they are active; adding `w.mooringSystem.isActive()` to `hasActivePostSolveSubsystems` (L5891) keeps that true.
- **Per substep:** for each line in index order: refresh body-end targets from `liveBodyPoseForRod` (L3722; non-dynamic bodies return `sim.pos/rot`, so static driver bodies moved by `setBodyPos` between steps work); `predictMoorNodes`; then `iterations` sweeps of red-black `solveMoorSegment`, `solveMoorSeabed`, and end solves. A body end uses the positional part of `solveRodAttachmentWorld` (L3753): K = (w_node + w_body)I − [r]× I_b⁻¹ [r]×, body correction via `applyBodyPosCorrectionForRod` (L3739), which wakes sleeping islands. Kinematic/static bodies have w_body = 0 and receive no correction. Then `updateMoorVelocities`.
- **Wave time:** `stepMarineSubstep` (L5002) samples `t = marineSystem.time` (L5010) and advances it by h (L5226) in the pre-solve helper (L5884). At post-solve the cable therefore samples `marineSystem.time - h` when `marineSystem.isActive()` (bodies attached). `MarineSystem.isActive` is `bodies.len > 0` and `MarineEnv` has no current field, so when marine is inactive the mooring system uses its own `env`/`time` and advances `time += h` after each substep. Fluid velocity = wave velocity + `current`. Same rule in all kernels.
- **Hash:** `worldStateHash` hashes the mooring system when active (next to marine at L6642).
- **Snapshot:** `snapshot.nim` `activeOptionalSubsystems` / `hasActiveOptionalSubsystem` (marine at L320/L332) add `mooringSystem`; saving returns `seUnsupportedActiveSubsystem`.
- **Prescribed fairlead motion** (snap-load gates): a static driver body repositioned with `setBodyPos` between `step()` calls (kinematic bodies are not integrated by `integrateBodyForces`, L1526).

---

## 5. Cartograph search (this cycle)

- Links present (`.cartograph/library` → Widget_Library, `.cartograph/departments` → Departments). 47 `universal/*` Nim widgets; `library/modeling`, `library/modeling-sendcutsend-dfm-python` and `departments/woodworking` hold Python/OpenSCAD modelling widgets (Nim-unsupported for this slice). Nothing edited.
- Keyword search over library + departments (history excluded): `catenary|mooring|seabed` → **0 hits**. Root finding: only `bisectGlauert` (aerodynamics, L155, private) and `solveDispersionNewton` (marine, L576), both problem-specific → **no reusable root solver**. Drag: `evalMorisonWrench` (marine L1031, isotropic hull drag), PBF/rheology semi-implicit drag factors, orbital atmospheric drag → **not reusable** for slender-cable normal/axial Morison.

| Widget (library version) | Signatures checked | Fit |
|---|---|---|
| `universal-marine-hydro3d-nim` v1.0.0 (cg src identical) | `evalWaveKinematics(env, p, t, useWheeler)` L792, `evalWaveSurface` L766, `wheelerZ` L783, `initMarineEnv` L599 | **Reuse in adapter** for u, u̇, η and water/seabed data |
| `universal-curve-validation-nim` v1.0.0 (cg identical; already wrapped by `src/nim_physics/validation.nim`) | `initReferenceCurve`, `evalCurve`, `validateAgainstCurve` L83, `estimateConvergenceOrder` L160 | **Reuse in tests** for catenary shape / load–excursion curves and order in N |
| `universal-cosserat-rod3d-nim` v1.2.0 | rod attach/plane friction patterns (via world) | Pattern reuse only; bilateral stretch, not tension-only |
| `universal-fp-state-hash-nim` v1.0.0 | `updateFloat`, `finish` | Reuse through engine `StateHasher` for determinism hashes |
| `universal-symplectic-integrators-nim` v1.1.0 | `stepSymplecticEuler`, Verlet, RK4 on `State3D` | Non-fit: single-particle explicit states, no constraint coupling |
| `universal-onb3d-nim` v1.0.0 | `duffOnb`, `reprojectTangent` | Not needed (tangent from segments) |
| `universal-heightfield3d-nim` v1.0.0 | `initHeightField`, queries | Later sloping bathymetry only |
| `universal-bench-stats-nim` v1.0.0 | `computeBenchStats`, `parseAllocStatsText` | Benchmark harness reuse |
| vec3 math | widgets carry private vec3 copies; engine `src/nim_physics/math/vec3.nim` | Widget keeps a small self-contained `MoorVec3` (stdlib-only rule) |

**Decision:** NEW `universal-mooring-cable3d-nim` v1.0.0 extracted into `cg/` and live-imported by the adapter; Gate 4 **47/47 → 48/48 live**. Extraction candidates afterwards: elastic catenary solver (reusable for cable statics).

---

## 6. Frozen gates — `tests/test_slice56_mooring_cables.nim` (f64 and f32, through real `PhysicsWorld[T].step()` / `stepParallel()`)

| Gate | Check | f64 tolerance | f32 tolerance |
|---|---|---|---|
| S56-1 | suspended elastic catenary shape, N = 8/32/128 | RMS ≤ 0.5% / 0.05% / 0.005% of sag; order ≥ 1.8 | RMS ≤ 0.6% / 0.2% / 0.2% of sag (precision floor §2.1; tighten if line-local storage removes it) |
| S56-1t | last-segment tension vs analytic midpoint | ≤ 0.2% (N=8), ≤ 0.02% (N=32) | ≤ 1% |
| S56-2 | seabed touchdown + load–excursion, Note 222 §4 table (X = 310..370 m), recomputed MIT values x = 299.543 m, H = 1,210,658 N | RMS ≤ 0.1% of depth at N = 40; T_f within 1%; penetration ≤ 1e-9 m | RMS ≤ 0.3% of depth; T_f within 2% |
| S56-3 | tension-only slack | compressive multiplier count = 0 | same |
| S56-4 | vertical stretch & submerged weight; partial submergence vs submerged length integrated along line; buoyant line slack and rising | stretch rel. 1e-9; tension 1e-6 rel.; partial 0.5% | stretch 1e-4; tension 0.2%; partial 1% |
| S56-5 | steady current: drag = −support reaction; deflection grows with U | balance ≤ 0.01% (prototype ≤ 0.004%) | balance ≤ 10% |
| S56-6 | wave-driven dynamics finite, Wheeler zone finite; sample time = substep start | finite | finite |
| S56-7 | seabed friction split, uniform nodal pull at 0.9 and 1.1 μW, axial & transverse | stick at 0.9, slip at 1.1 | same |
| S56-8 | moored marine buoy, 1–4 spread lines, offset vs elastic load–excursion; two-way coupling | offset H within 1%, slope within 2% | within 3% |
| S56-9 | snap loads from static driver body | tension ≥ 0, finite peaks | same |
| S56-10 | determinism S == T1 == T4 == T8 bit-exact, all solve orders, ARC == ORC, allocCount = 0 steady state | exact | exact |
| S56-11 | substep invariance of static shape, substeps 1..16 | ≤ 0.01% of sag | ≤ 0.2% of sag |
| S56-12 | snapshot guard `seUnsupportedActiveSubsystem`; `nimble verify_pkg` local/git-URL/develop; Gate 4 48/48 | pass | pass |
| S56-13 | added mass: taut-line transverse & axial periods vs string/rod theory for none/isotropic/anisotropic | within 2% (prototype 0.95% / 1.9%) | transverse within 3%; axial f64 only |
| S56-14 | clump weight / inline buoy: vertical support balance and kink | balance within 1% | within 3% |
| S56-15 | momentum: free line (no ends attached, no drag/current) horizontal momentum conserved | rel. 1e-10 | rel. 1e-4 |

Settled criterion: f64 max node speed < 1e-8 m/s; f32 uses a fixed settle duration (speed floor ≈ 1e-2 m/s).

**Adversarial sweeps (S56-A):** EA ∈ {1e3, 1e5, 1e8, 1e10} N × N ∈ {2, 8, 32, 128} × substeps ∈ {1, 4, 16}; depth ∈ {5, 25, 100, 1000} m; current ∈ {0, 0.5, 1, 2, 3} m/s; line/body mass ratio ∈ {1:1000, 1:1, 10:1}; seabed μ ∈ {0, 0.1, 1}; dt ∈ {1/30, 1/60, 1/240}; wave amplitude up to steepness limit. Invariants: all state finite, segment tension ≥ 0, seabed penetration ≤ 1e-6 m (f64) / 1e-3 m (f32), stretch ≤ 10% except EA = 1e3 (very soft; only finiteness required), determinism across thread counts. Note 222-era sweep observation: EA = 1e3 does not settle (rms hundreds of metres), so soft lines are checked for finiteness only.

**Benchmark/example:** `examples/mooring_cable.nim` (spread-moored buoy in JONSWAP sea with current, prints fairlead tensions) added to `nimble examples`; benchmark row "mooring: 4 lines × 32 segments + marine buoy" in `benchmarks/bench_suite.nim` with alloc audit row 0.00.

---

## 7. Build checklist for Cycle 223
1. Implement widget per §3 (line-local coordinates, non-negative tension, anisotropic added mass, clump/buoy nodes).
2. Adapter + world/snapshot/hash hooks per §4; `cg/` extraction; Gate 4 ledger.
3. Gates §6 in f64/f32, ARC/ORC; re-measure f32 floor with line-local storage.
4. Example, benchmark row, `nimble test`, `nimble bench_allocs`, `nimble verify_pkg`.
5. Record build in Note 224; do not push outside the nightly push.
