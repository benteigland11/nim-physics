# 015 — Dynamics, Solver & Queries Build Slice 4 Pre-Flight

**Cycle:** 14 (Slot 2 — Research & Final Spec)  
**Date:** 2026-12-17  
**Feeds directly into:** Cycle 15 (Slot 3 — Build Slice 4: Layer 3 Rigid-Body World, `TGS_Soft` Solver, Queries/CCD & Core Joints)

---

## 1. Scope & Synthesis

Build Slice 4 integrates the research from Notes **005** (generational arena & Hot/Cold AoS storage), **006** (`TGS_Soft` / Soft Step solver), **009** (islands, Jolt 3-point sleeping, greedy bitmask graph coloring), **013** (sorted-merge contact cache, Duff 2017 ONB + tangent impulse re-projection, 2×2 block 2D Coulomb disk friction, single-shot restitution), and **014** (watertight Ize 2013 ray–AABB, ordered BVH raycast/sweep, GJK-Raycast linear-cast CCD, and `TGS_Soft` Distance / Ball-Socket / Hinge joints) into a complete, deterministic, generic-`T: SomeFloat` (`float32` & `float64`) 3D rigid-body simulation pipeline.

This pre-flight note:
1. Documents **four critical end-to-end integration traps** caught empirically by running `vault/prototypes/slice4_preflight_sim.nim` against the real Layer 0–2 modules (`src/nim_physics.nim`).
2. Finalizes the exact module layout, types, and public APIs for `src/nim_physics/collision/queries.nim` and `src/nim_physics/dynamics/*.nim`.
3. Sets empirically calibrated numerical invariant tolerances (`DYN-1` .. `DYN-10`, `Q-1` .. `Q-3`, `J-1` .. `J-3`) across `float32` and `float64`.
4. Records the Cartograph search, reuse, and extraction plan for Cycle 15.

---

## 2. Empirical End-to-End Integration Verification & Traps Caught

Prototype: `vault/prototypes/slice4_preflight_sim.nim` compiled with Nim 2.4.4 (`--mm:arc -d:release --passC:-ffp-contract=off`, plus Debug and `-march=native` bitwise checks) directly importing `src/nim_physics.nim`.

### 2.1 Layer 0–2 Sign & API Contracts Confirmed
- `transform*(rotation: Quat[T]; translation: Vec3[T]): Transform[T]` takes **rotation first, translation second**.
- `ContactManifold[T].normal` points **from A to B**; `ContactPoint[T].penetration > 0` for overlap (`sep0 = -penetration`).
  - Relative velocity at contact: `vRel = (vB + cross(wB, rB)) - (vA + cross(wA, rA))`, `vn = dot(vRel, n)` (`vn < 0` when approaching).
  - Separating impulse `dLambda > 0` applies `-dLambda * n` to A and `+dLambda * n` to B.
- `gjkClosestPoints` takes `(suppA, suppB: SupportFn[T])` closures; wrap `supportWorld(sA, xfALoc, d)` with local-origin shift `origin = xfA.translation` for speculative distance queries.

### 2.2 Four Critical Integration Traps Caught Empirically

1. **Trap 1 — Soft-Constraint Impulse Damping Units (`iCoeff * normalImpulse`):**
   - **Bug:** Writing `dLambdaN = -normalMass * (mCoeff * (vn + bias) + iCoeff * normalImpulse)` multiplies `iCoeff * normalImpulse` by `normalMass` (giving units `kg^2·m/s` instead of `kg·m/s`), which destabilizes heavy stacks (100:1 `heavyYErr = 0.87 m`, 10-box `finalKE = 0.61 J`).
   - **Mandatory rule:** Use Ross Nordby / Box2D v3's exact dimensionless form:
     ```nim
     let dLambdaN = -pt.normalMass * mCoeff * (vn + bias) - iCoeff * pt.normalImpulse
     ```
     Fixing this single parenthesis dropped 10-box `finalKE` by **2,800×** (`0.61 J -> 2.17e-4 J`) and 100:1 `heavyYErr` by **111×** (`0.87 m -> 7.84e-3 m`).

2. **Trap 2 — Single-Shot Restitution Placement vs. Relaxation & Later Substeps:**
   - **Bug:** Applying restitution inside substep 0 (before the relaxation pass or before substeps `1..substeps-1`) causes relaxation and subsequent substeps to see `vn = +e*|vn0| > 0` with `oldN > 0`, clamping `normalImpulse` downward and **completely erasing the bounce** (`peakH = 0.0000 m` for all `e`).
   - **Mandatory rule:** Apply single-shot rigid-mass restitution **once AFTER all substeps and relaxation passes complete** (Box2D v3 `b2ApplyRestitution` order), gated by `vn0 < -cfg.restitutionThreshold` and `normalImpulse > 0`, and **do not** store the restitution impulse back into the cached `normalImpulse` (store impulses before `applyRestitution`, or apply restitution directly to velocities without mutating cached `normalImpulse`).

3. **Trap 3 — Speculative Contact Warm-Starting & Dynamic Margin:**
   - **Bug A:** Using a tiny constant speculative margin (`0.05 m`) allows a `60 m/s` sphere (`1.0 m/frame`) to tunnel straight through a `0.1 m` thin wall.
   - **Bug B:** Warm-starting speculative contacts (`sep0 > 0`) across substeps re-applies the one-shot braking impulse on substeps `1..3`, stopping the projectile prematurely at `x = 0.25` instead of the wall surface `x = 0.70`.
   - **Mandatory rule:** Compute per-pair speculative margin as `pairSpec = max(cfg.speculativeMargin, length(vB - vA) * dt)` (when `cfg.speculativeMargin > 0`), and **skip warm-starting whenever `sep0 > 0`**. Result: exact stop at `x = 0.7000` (`0.95 - 0.25`) with zero tunneling.

4. **Trap 4 — 3D 4-Point Box Stack Iterations & Midpoint Lever Arms:**
   - In 3D, a box resting on a plane has 4 corners; 1 velocity iteration per substep introduces sequential-corner tilt. Running **`velocityIterations = 2`** per substep (with `substeps = 4`) stabilizes 10-box 3D stacks to `topDriftXZ < 2 cm` and `finalKE = 2.17e-4 J` over 5 s.
   - Use the contact midpoint `mid = (worldA + worldB) * 0.5` for lever arms `rA = mid - posA`, `rB = mid - posB` so `(posA + rA) == (posB + rB)` identically (preventing artificial penetration-depth torque couples).

### 2.3 Measured Pre-Flight Benchmark Numbers (`slice4_preflight_sim.nim`, `dt = 1/60 s`, `substeps = 4`, `velIters = 2`)

| Test | Scenario | `float32` Measured | `float64` Measured | Bitwise Debug=Release=Native? |
| :--- | :--- | :---: | :---: | :---: |
| **S-1** | 10-box 3D resting stack (5 s) | `maxYErr=2.77e-2 m`, `driftXZ=1.97e-2 m`, `KE=1.52e-3 J` | `maxYErr=2.79e-2 m`, `driftXZ=1.47e-2 m`, `KE=2.17e-4 J` | **Exact** (`0x20a9120b600936c6` / `0xbceb7fe19b947fdd`) |
| **S-2** | 100:1 heavy-on-light 3D stack (3 s, 60 Hz) | `lightYErr=6.53e-3 m`, `heavyYErr=1.30e-2 m` | `lightYErr=1.64e-3 m`, `heavyYErr=7.84e-3 m` | Exact |
| **S-3** | Sphere bounce `h0=5 m` (`e=0, 0.5, 0.8, 1.0`) | `0.0000, 1.1988, 3.1698, 4.9909 m` | `0.0000, 1.1988, 3.1698, 4.9909 m` | Exact |
| **S-4b** | Pure 2D Coulomb disk (0°/22.5°/45°) | `aniso=0.000244%`, `angErr=0.000022°` | `aniso=0.000000%`, `angErr=0.000000°` | Exact |
| **S-5** | Free-space 3D off-center collision | `|ΔP|=1.29e-6`, `|ΔL|=4.77e-2` | `|ΔP|=9.74e-16`, `|ΔL|=4.77e-2` | Exact |
| **S-6** | 5-box stack sleeping (`0.5 s` threshold) | Slept at step 31 (`0.52 s`) | Slept at step 32 (`0.53 s`) | Exact |
| **S-7** | `60 m/s` sphere vs `0.1 m` wall (speculative) | `finalX=0.7000` (`tunneled=false`) | `finalX=0.7000` (`tunneled=false`) | Exact |

*(Note on S-5 `|ΔL|`: linear momentum `P` is conserved to machine epsilon; the `4.77e-2` angular momentum drift arises from freezing `rA, rB` at start-of-frame `pos` while `deltaPos` advances during substeps. Refreshing `rA, rB` from `pos + deltaPos` in scientific mode is tracked as an optional precision mode.)*

---

## 3. Finalized Build Slice 4 Module Layout & API Spec

### 3.1 Layer 2 Extension: `src/nim_physics/collision/queries.nim`
- `rayAabb*[T: SomeFloat](origin, dir: Vec3[T]; b: Aabb[T]; maxFraction: T = T(1)): tuple[hit: bool, fraction: T]` — IEEE-754 safe + Ize (2013) `1 + 2*gamma_3` watertight slab test.
- `raycast*[T: SomeFloat](tree: DynamicBvh[T]; origin, dir: Vec3[T]; maxFraction: T; cb: proc(userId: int32; curMaxFrac: T): T)` — ordered closest-first BVH traversal with dynamic `maxFraction` pruning.
- `sweepAabb*[T: SomeFloat](tree: DynamicBvh[T]; bounds: Aabb[T]; disp: Vec3[T]; maxFraction: T; cb: proc(userId: int32; curMaxFrac: T): T)` — Minkowski-inflated closest-first AABB sweep.
- `raycastSphere*`, `raycastBox*`, `raycastCapsule*` — analytic shape raycasts returning `RayHit[T](hit, fraction, point, normal)`.
- `castShape*[T: SomeFloat](a: ConvexShape[T]; xfA: Transform[T]; dispA: Vec3[T]; b: ConvexShape[T]; xfB: Transform[T]; dispB: Vec3[T]; distTol: T = T(1e-4)): SweepHit[T]` — analytic sphere–sphere fast-path + local-origin van den Bergen (2004) GJK-Raycast fallback.

### 3.2 Layer 3 Dynamics Modules (`src/nim_physics/dynamics/`)

1. **`src/nim_physics/dynamics/arena.nim`** (Note 005)
   - `BodyHandle* = object index*, gen*: uint32`, `InvalidBodyHandle*`
   - `BodyType* = enum btStatic, btKinematic, btDynamic`
   - `BodySetKind* = enum bsStatic, bsAwake, bsSleeping`
   - `BodyState*[T: SomeFloat]` (hot solver state: `linVel, invMass, angVel, flags, deltaPos, deltaRotVec`)
   - `BodySim*[T: SomeFloat]` (warm sim data: `pos, rot, shape, force, torque, invMass, invInertiaBody, invInertiaWorld, friction, restitution, linDamping, angDamping, gravityScale, handle`)
   - `BodyMeta*` (cold metadata: `userData, proxyId, islandId, sleepTime, sleepSpheresInit, ccdEnabled`)
   - `BodyArena*[T: SomeFloat]`: `createBody`, `destroyBody` (FIFO free list + O(1) swap-remove), `isAlive`, `getState`, `getSim`, `setAwake`, `setSleeping`.

2. **`src/nim_physics/dynamics/islands.nim`** (Note 009)
   - `UnionFind*`: path-halving + union-by-rank `initUnionFind`, `find`, `unite`.
   - `IslandResult*`: deterministic `buildIslands*(bodyCount: int; edges: openArray[tuple[a, b: int32]]): IslandResult` assigning canonical island IDs sorted by minimum body index.

3. **`src/nim_physics/dynamics/graph_color.nim`** (Note 009)
   - `GraphColorResult*`: greedy bitmask edge-colorer `colorConstraints*(bodyCount: int; edges: openArray[tuple[a, b: int32]]; numColors: int = 24; staticColorStart: int = 20): GraphColorResult` placing dynamic–static contacts into `staticColorStart ..< numColors - 1` and overflow into `numColors - 1`.

4. **`src/nim_physics/dynamics/sleeping.nim`** (Note 009)
   - `SleepConfig*[T: SomeFloat]` (`maxMovement: T = T(0.03)`, `timeBeforeSleep: T = T(0.5)`)
   - `SleepTracker*[T: SomeFloat]`: Jolt 3-point bounding-sphere envelope (`resetSleepTracker`, `updateBodySleep` returning `bool` canSleep).

5. **`src/nim_physics/dynamics/contact_cache.nim`** (Note 013)
   - `duffOnb*[T: SomeFloat](n: Vec3[T]): tuple[t1, t2: Vec3[T]]` — Duff et al. (2017) branchless ONB.
   - `reprojectTangentImpulse*[T: SomeFloat](oldNormal, newNormal: Vec3[T]; j1Old, j2Old: T): tuple[j1, j2: T]`
   - `ContactCache*[T: SomeFloat]`: double-buffered sorted-merge cache keyed by canonical `PairKey`, matching by `featureId`.

6. **`src/nim_physics/dynamics/joints.nim`** (Note 014)
   - `JointKind* = enum jkDistance, jkBallSocket, jkHinge`
   - `JointHandle*`, `JointDef*[T: SomeFloat]`, `JointState*[T: SomeFloat]`
   - `prepareJoints`, `warmStartJoints`, `solveJoints` executing inside the `TGS_Soft` substep loop (exact 3×3 block Ball-Socket, 5-DOF Hinge with optional angle limits + velocity motor, soft Distance joint with per-substep anchor updates).

7. **`src/nim_physics/dynamics/solver.nim`** (Notes 006, 013, 014)
   - `SoftCoeffs*[T: SomeFloat]`, `computeSoftCoeffs*[T: SomeFloat](hertz, zeta, h: T): SoftCoeffs[T]`
   - `SolverConfig*[T: SomeFloat]` (`substeps = 4`, `velocityIterations = 2`, `contactHertz = 30`, `contactDampingRatio = 1.0`, `maxPenetrationBias = 4.0`, `restitutionThreshold = 1.0`, `speculativeMargin = 0.02`, `enableWarmStarting = true`, `enableRelaxation = true`, `gyroMode = gmImplicitEuler`).
   - `solveContacts*`, `applyRestitution*` (post-substep single-shot rigid-mass restitution), exact 2×2 block + 2D Coulomb disk friction.

8. **`src/nim_physics/dynamics/world.nim`**
   - `PhysicsWorld*[T: SomeFloat]` tying together `BodyArena[T]`, `DynamicBvh[T]`, `ContactCache[T]`, `Joints`, `Islands`, `GraphColor`, `Sleeping`, `SolverConfig[T]`, and `queries.nim` (`raycast`, `sweepShape`, opt-in linear-cast CCD).
   - `initWorld*`, `createBody*`, `destroyBody*`, `addJoint*`, `removeJoint*`, `applyForce*`, `applyImpulse*`, `step*(dt: T)`, `worldStateHash*(): uint64`.
   - Re-exported cleanly from `src/nim_physics.nim`.

---

## 4. Calibrated Numerical Invariant Test Plan (`tests/test_dynamics.nim`)

All tests run parameterized over **both `float32` and `float64`**, under `--mm:arc` and `--mm:orc`, and with bitwise Debug/Release/`-march=native` verification:

- **DYN-1 (Generational Arena):** Stale handle detection after destroy + FIFO slot reuse; O(1) swap-remove preserves all surviving handle-to-body mappings across 1,000 random create/destroy ops.
- **DYN-2 (Islands & Graph Coloring):** Canonical island IDs independent of edge insertion order; GC-1 zero-conflict per color; GC-2 partition completeness; GC-3 static-last priority.
- **DYN-3 (10-Box 3D Resting Stack, 5 s @ 60 Hz):** `maxYErr < 0.05 m`, `topDriftXZ < 0.05 m`, `finalKE < 5e-3 J` (`f32`) / `< 1e-3 J` (`f64`).
- **DYN-4 (100:1 Heavy-on-Light 3D Stack, 3 s @ 60 Hz, 60 Hz contact):** `lightYErr < 0.02 m`, `heavyYErr < 0.03 m`, zero NaN/explosion.
- **DYN-5 (Restitution `e^2` Bounce Height, `h0 = 5 m`):** `e = 0` gives `peakH < 1e-3 m`; `e in {0.5, 0.8, 1.0}` matches `e^2 * h0` within `0.08 m` (and `< 0.02 m` for `e = 1.0`).
- **DYN-6 (Isotropic 2D Coulomb Disk Friction):** Pure single-point slide at 0°, 22.5°, 45° has anisotropy `< 0.01%` and direction error `< 0.01°` (vs 11.6° box-clamp).
- **DYN-7 (Free-Space 3D Collision Momentum Conservation):** `|ΔP| < 1e-5` (`f32`) / `< 1e-13` (`f64`).
- **DYN-8 (Sleeping & Waking):** 5-box stack sleeps within `< 1.5 s`; applying an impulse or dropping a new body wakes the entire island immediately.
- **DYN-9 (Speculative Anti-Tunneling & Linear-Cast CCD):** `60 m/s` sphere stops cleanly at `0.1 m` thin wall (`tunneled == false`, `|x - 0.70| < 0.01 m`).
- **DYN-10 (Bitwise Determinism):** Identical 64-bit `worldStateHash()` across repeated runs, and across Debug / Release / `-march=native` builds.
- **Q-1..Q-3 (Queries & GJK-Raycast):** Watertight ray–AABB (0/10,000 seam misses), 0/1,000 BVH vs brute-force mismatches, GJK-Raycast TOI accuracy within `2e-5` (`distTol = 1e-4`).
- **J-1..J-3 (Core Joints):** Distance pendulum `|L - L0| < 2e-3 m`, 50:1 Ball-Socket 10-link chain stable (`< 0.25 m` drift), 5-DOF Hinge `posErr < 2e-3 m`, `axisErr < 1e-3 rad`, motor `|ω - target| < 1e-5 rad/s`.

---

## 5. Cartograph Search, Reuse & Extraction Plan

- **Searched on 2026-12-17:**
  - `.cartograph/departments/`: only `woodworking` (no physics/simulation department).
  - `.cartograph/library/`: 8 existing Nim widgets in `universal/` (all extracted in Slices 1–3: `quat3d`, `aabb3d`, `fp-state-hash`, `symplectic-integrators`, `rigid-rotation`, `dynamic-bvh3d`, `gjk-epa3d`, `contact-manifold3d`), plus 5 Python/OpenSCAD woodworking widgets in `modeling/`.
  - **Gap:** No generational arena, union-find, graph-coloring, branchless ONB, watertight ray–AABB, or soft-joint Nim widgets exist yet.
- **Reuse in Cycle 15:** Build Slice 4 directly builds on Layer 0–2 modules backing all 8 validated Nim widgets.
- **Planned Cartograph Extractions in Cycle 15** (validate with `cartograph validate` before `cartograph checkin`):
  1. `universal-gen-arena-nim` — generic 64-bit generational handle arena with FIFO slot recycling and O(1) swap-remove dense backing.
  2. `universal-union-find-nim` — path-halving + union-by-rank disjoint-set forest with deterministic canonical component labeling.
  3. `universal-graph-coloring-nim` — greedy bitmask undirected edge-colorer with configurable priority ranges and overflow bucket.
  4. `universal-onb3d-nim` — Duff et al. (2017) branchless 3D orthonormal basis + tangent-impulse re-projection.

---

## 6. Build Slice 4 Execution Checklist (Cycle 15)

1. Re-check `.cartograph/library/` before creating files.
2. Implement `src/nim_physics/collision/queries.nim` (Ize 2013 watertight `rayAabb`, ordered BVH `raycast`/`sweepAabb`, analytic raycasts, `castShape` GJK-Raycast).
3. Implement `src/nim_physics/dynamics/{arena,islands,graph_color,sleeping,contact_cache,joints,solver,world}.nim` following §2.2 mandatory rules (units-exact `iCoeff * normalImpulse`, post-substep `applyRestitution`, skip warm-start for `sep0 > 0`, dynamic speculative margin, midpoint lever arms, `velIters = 2`).
4. Export Layer 3 + `queries` from `src/nim_physics.nim`.
5. Implement `tests/test_dynamics.nim` covering `DYN-1..DYN-10`, `Q-1..Q-3`, `J-1..J-3` across `float32`/`float64`.
6. Run `nimble test` under `--mm:arc`, `--mm:orc`, Debug, Release, and `-march=native` and verify 100% pass + bitwise hash identity.
7. Extract, validate, and check in the 4 new Cartograph widgets listed in §5.
8. Record results in `vault/016-slice4-build-results.md`, update `INDEX.md`, `ARCHITECTURE.md`, `OPEN_QUESTIONS.md`, increment `cycle` and `builds_completed` in `CYCLE_STATE.json`, and commit locally on `main`.

---

## 7. References

- Catto, E. (2024). *Solver2D / Box2D v3 Soft Step (`TGS_Soft`)*. https://box2d.org/posts/2024/02/solver2d/
- Nordby, R. (2019). *BEPUphysics v2 Soft Constraints*.
- Duff, T. et al. (2017). *Building an Orthonormal Basis, Revisited*. JCGT 6(1).
- Ize, T. (2013). *Robust BVH Ray Traversal*. JCGT 2(2).
- van den Bergen, G. (2004). *Ray Casting against General Convex Objects with Application to Continuous Collision Detection*.
- Rouwe, J. (2022–2025). *Jolt Physics* (3-point bounding-sphere sleep detector, LinearCast CCD).
