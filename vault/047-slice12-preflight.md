# 047 — Build Slice 12 Pre-Flight Spec: Reduced-Coordinate Articulations (Featherstone $O(n)$ ABA, Impulse Coupling & `PhysicsWorld` Integration)

**Date:** 2026-12-18  
**Cycle:** 46 (Slot 2 — Build Slice 12 Pre-Flight Spec)  
**Builds on:** Notes `045-featherstone-aba-spatial-algebra-and-articulations.md` & `046-articulation-impulse-coupling-limits-and-world-integration.md`  
**Target build wake:** Cycle 47 (Slot 3 — Build Slice 12)

---

## 1. Scope of Build Slice 12

Implement reduced-coordinate articulated multibody dynamics (fixed-base and floating-base trees) across generic `T: SomeFloat` (`float32` and `float64`) with zero steady-state heap allocations and 100% bitwise determinism across `step` / `stepParallel` (`T = 1..8`):

1. **`src/nim_physics/math/mat3.nim`**: Add `+`, `-`, `*(m: Mat3[T], s: T)`, `skew(v: Vec3[T])`, and `outer(a, b: Vec3[T])` (verified zero symbol collisions across `src/`).
2. **`src/nim_physics/dynamics/spatial.nim`**: 6D Plücker spatial vector algebra (`SpatialVec[T]`, `SpatialTransform[T]`, `SpatialInertia[T]`, `Cholesky6[T]`, motion/force transforms, spatial cross products, symmetric $3\times 3$ block inertia congruence `transformInertiaToParent`, exact $3\times 3$ & $6\times 6$ SPD Cholesky).
3. **`src/nim_physics/dynamics/articulation.nim`**: Unified fixed-base & floating-base Featherstone $O(n)$ ABA & $O(n)$ RNEA, implicit joint PD servos & armature, Symplectic Euler + true 4-component Quaternion-ODE RK4 integrators, $O(d)/O(n)$ Featherstone impulse propagation (`querySpatialImpulseResponse`, `queryJointInvMass1`, `queryJointInvMass3`, `applyImpulseFullTree`, `queryPairSpatialInvMass`), 1-DOF revolute/prismatic limits, and 3-DOF spherical swing-twist cone limits reusing Cartograph `universal-swing-twist3d-nim`.
4. **`src/nim_physics/dynamics/world.nim`**: Non-invasive `PhysicsWorld[T]` integration (`articulations*: seq[Articulation[T]]`, `addArticulation`, `destroyArticulation`, read-only `DynamicBvh.queryAabb` against `ckConvex` / `ckTriMesh` / `ckHeightField` / `ckCompound`, bi-directional articulation ↔ maximal rigid-body impulse coupling, 2×2 Coulomb disk friction, `step` / `stepParallel` bitwise parity, backward-compatible `worldStateHash`).
5. **`src/nim_physics.nim`**: Import & export `spatial` and `articulation`.
6. **`tests/test_slice12_articulations.nim`**: Full `ART-1 .. ART-10` unit & numerical invariant suite across `float32` and `float64`.
7. **`benchmarks/bench_suite.nim`**: Add `articulation_ragdolls_8` (8 floating 7-link articulated ragdolls with 1-DOF + 3-DOF limits colliding with static floor + maximal rigid boxes) verifying `0.00 allocs/step` and exact `T = 1..8` hashes.
8. **Cartograph extraction**: Create, validate, and check in `universal-featherstone-aba-nim` v1.0.0.

---

## 2. Live Codebase Integration Audit — 9 Traps Caught Before Coding

Audited `src/nim_physics/math/{mat3,quat}.nim`, `src/nim_physics/collision/broadphase.nim`, `src/nim_physics/dynamics/{arena,joints,world}.nim`, `tests/`, and `benchmarks/bench_suite.nim`:

1. **Trap 1 — `Mat3[T]` lacks `+`, `-`, `*(Mat3, T)`, `skew`, `outer`:** `mat3.nim` currently exports only `*(Mat3, Vec3)` and `*(Mat3, Mat3)`. `grep` across `src/` confirms zero existing `skew` or `outer` symbols. **Fix:** Add these 5 inline funcs directly to `src/nim_physics/math/mat3.nim` so `spatial.nim` and future modules share them with zero overload ambiguity.
2. **Trap 2 — `quat.nim` already exports `toQuat(m: Mat3[T])` & `quatFromRotationVector(r: Vec3[T])`:** Re-defining `expQuat` or `quatFromMat3` in `spatial.nim`/`articulation.nim` would duplicate existing Layer 0 math. **Fix:** Reuse `quatFromRotationVector` and `toQuat` directly from `../math/quat`.
3. **Trap 3 — `xWorld[i]` (`SpatialTransform[T]`) vs `Transform[T]` (`rot, pos`) convention:** In Featherstone RBDA, `xWorld[i] = (E_{iW}, r_{iW}) = {}^i X_W` transforms vectors *from world to link $i$*. Therefore link $i$'s world origin is `posW = xWorld[i].r` and its world orientation matrix is `R_{Wi} = transpose(xWorld[i].E)`. **Fix:** Maintain `qWorld[i]: Quat[T]` directly during `forwardKinematics` (composing parent `qWorld[p]` with joint quaternion) so `linkWorldTransform(art, i)` avoids `Mat3 -> Quat` extraction roundoff in `float32`, while keeping `xWorld[i].E = transpose(toMat3(qWorld[i]))` exact.
4. **Trap 4 — `DynamicBvh.queryAabb` appends without clearing & returns BVH traversal order:** `broadphase.nim:355` (`queryAabb(tree, bounds, outIds, scratchStack)`) does `outIds.add(...)` without clearing `outIds`, and order depends on BVH topology. **Fix:** Always call `w.scratch.artBvhIds.setLen(0)` before each link query and insertion-sort `artBvhIds` in ascending `int32` order so articulation contact ordering is 100% canonical and deterministic.
5. **Trap 5 — Contact normal sign invariant (`A -> B`) across all 4 collider kinds:** `evalNarrowPairMulti` enforces `m.normal` pointing from body `A` to body `B`. When colliding world body `ib` (`A`) against articulated link `(artIdx, linkIdx)` (`B`):
   - `ckConvex`: `collideWithSpeculative(bodyShape, bodyXf, linkShape, linkXf, pairSpec)` -> already `A -> B`.
   - `ckTriMesh`: `collideConvexVsTriMesh(linkShape, linkXf, staticMeshes[idx], bodyXf, pairSpec, ms)` -> returns `A=TriMesh -> B=Link` (already `A -> B`).
   - `ckHeightField`: `collideConvexVsHeightField(linkShape, linkXf, heightFields[idx], bodyXf, pairSpec, ms)` -> returns `A=HeightField -> B=Link` (already `A -> B`).
   - `ckCompound`: `collideCompoundVsConvex(compounds[idx], bodyXf, linkShape, linkXf, pairSpec, ms)` -> returns `A=Compound -> B=Link` (already `A -> B`).
   Apply `+j * n` to link `B` and `-j * n` to maximal dynamic body `A`.
6. **Trap 6 — `stepParallel` vs `step` bitwise parity & island worker data races:** Do **not** insert articulation links into `w.arena` or `w.bvh` (would bloat `nBodies`, `DynamicBvh`, `BodyHandle`, and SIMD color batches).
   - When `w.articulations.len == 0`: **zero overhead**, untouched hot path.
   - When `w.articulations.len > 0`: gather articulation broadphase/narrowphase contacts once per frame before substeps (or per-substep for fast articulated links). In `stepParallel`, if any articulation has a contact with a dynamic `w.arena` body, bypass `islandTaskWorker` and execute the substep-synchronized loop (preserving parallel broadphase, narrowphase, and intra-island color phases) calling `stepArticulationsSubstep` at the exact same substep point as `step()`. If articulations touch only static/kinematic bodies, run `stepArticulationsSubstep` after `islandTaskWorker` (zero shared mutable state with `w.arena`). Both cases guarantee **100% bitwise-identical `worldStateHash`** between `step()` and `stepParallel()` across `T = 1..8`.
7. **Trap 7 — `worldStateHash` backward compatibility:** Existing benchmarks and tests hash `PhysicsWorld` with zero articulations. **Fix:** Guard articulation hashing with `if w.articulations.len > 0:` so all existing zero-articulation worlds produce **100% bit-for-bit identical hashes**.
8. **Trap 8 — Zero-allocation steady-state (`0.00 allocs/step`):** Pre-allocate all per-articulation ABA & impulse scratch buffers in `finalizeArticulation(art)` (and verify capacity in `addArticulation`), and pre-allocate `artContacts`, `artLimits`, `artBvhIds`, `artBvhStack` in `reserveScratch(w, ...)`. No per-step `seq` creation or resizing in `stepArticulationsSubstep`.
9. **Trap 9 — Body-frame spatial acceleration, Quaternion-ODE RK4 & Implicit-PD `D_eff` (Notes 045–046):**
   - Floating-base linear velocity integration MUST use `dv0 = baseAcc.lin` directly (never `baseAcc.lin - cross(w0, v0)`, which double-counts Coriolis).
   - `stepArticulationRk4` MUST integrate the 4-component quaternion ODE $\dot{q} = \frac{1}{2} q \otimes (0, \omega)$ with end-of-step normalization (true 4th order; avoids 2nd-order `expQuat(wAvg * dt)` regression).
   - Keep `dtImplicit = h` in Pass 2's cached `D1`/`D3inv` during the impulse pass (**6.4×** less stiff-PD contact sag at 0 extra factorizations).

---

## 3. Frozen Module API Specification

### 3.1 `src/nim_physics/math/mat3.nim` (Additions)
```nim
func `+`*[T: SomeFloat](a, b: Mat3[T]): Mat3[T] {.inline.}
func `-`*[T: SomeFloat](a, b: Mat3[T]): Mat3[T] {.inline.}
func `*`*[T: SomeFloat](m: Mat3[T]; s: T): Mat3[T] {.inline.}
func skew*[T: SomeFloat](v: Vec3[T]): Mat3[T] {.inline.}
func outer*[T: SomeFloat](a, b: Vec3[T]): Mat3[T] {.inline.}
```

### 3.2 `src/nim_physics/dynamics/spatial.nim`
```nim
type
  SpatialVec*[T: SomeFloat] = object
    ang*: Vec3[T]
    lin*: Vec3[T]

  SpatialTransform*[T: SomeFloat] = object
    E*: Mat3[T]   ## R_{BA}: rotates vectors from frame A to frame B
    r*: Vec3[T]   ## O_B - O_A expressed in frame A

  SpatialInertia*[T: SomeFloat] = object
    I*: Mat3[T]   ## Rotational inertia about link origin
    H*: Mat3[T]   ## m * [c]_x
    M*: Mat3[T]   ## m * I_3 (generalized symmetric 3x3 for articulated inertia)

  Cholesky6*[T: SomeFloat] = object
    L*: array[6, array[6, T]]

func zeroSpatialVec*[T: SomeFloat](): SpatialVec[T] {.inline.}
func spatialVec*[T: SomeFloat](ang, lin: Vec3[T]): SpatialVec[T] {.inline.}
func `+`*, `-`*[T: SomeFloat](a, b: SpatialVec[T]): SpatialVec[T] {.inline.}
func `-`*[T: SomeFloat](a: SpatialVec[T]): SpatialVec[T] {.inline.}
func `*`*[T: SomeFloat](a: SpatialVec[T]; s: T): SpatialVec[T] {.inline.}
func dot*[T: SomeFloat](a, b: SpatialVec[T]): T {.inline.}

func identitySpatialTransform*[T: SomeFloat](): SpatialTransform[T] {.inline.}
func compose*[T: SomeFloat](xCB, xBA: SpatialTransform[T]): SpatialTransform[T] {.inline.}
func applyMotion*[T: SomeFloat](X: SpatialTransform[T]; v: SpatialVec[T]): SpatialVec[T] {.inline.}
func applyMotionInv*[T: SomeFloat](X: SpatialTransform[T]; v: SpatialVec[T]): SpatialVec[T] {.inline.}
func applyForce*[T: SomeFloat](X: SpatialTransform[T]; f: SpatialVec[T]): SpatialVec[T] {.inline.}
func applyForceInv*[T: SomeFloat](X: SpatialTransform[T]; f: SpatialVec[T]): SpatialVec[T] {.inline.}
func crossMotion*[T: SomeFloat](v1, v2: SpatialVec[T]): SpatialVec[T] {.inline.}
func crossForce*[T: SomeFloat](v, f: SpatialVec[T]): SpatialVec[T] {.inline.}

func rigidBodySpatialInertia*[T: SomeFloat](mass: T; com: Vec3[T]; inertiaCom: Mat3[T]): SpatialInertia[T] {.inline.}
func `+`*[T: SomeFloat](a, b: SpatialInertia[T]): SpatialInertia[T] {.inline.}
func `-`*[T: SomeFloat](a, b: SpatialInertia[T]): SpatialInertia[T] {.inline.}
func `*`*[T: SomeFloat](Ia: SpatialInertia[T]; v: SpatialVec[T]): SpatialVec[T] {.inline.}
func transformInertiaToParent*[T: SomeFloat](X: SpatialTransform[T]; Ib: SpatialInertia[T]): SpatialInertia[T] {.inline.}

func solveSpd3*[T: SomeFloat](A: Mat3[T]; b: Vec3[T]): Vec3[T] {.inline.}
func invSpd3*[T: SomeFloat](A: Mat3[T]): Mat3[T] {.inline.}
func factorSpd6*[T: SomeFloat](Ia: SpatialInertia[T]): Cholesky6[T]
func solveChol6*[T: SomeFloat](c: Cholesky6[T]; b: SpatialVec[T]): SpatialVec[T] {.inline.}
```

### 3.3 `src/nim_physics/dynamics/articulation.nim`
```nim
type
  ArtJointKind* = enum
    ajFixed       ## 0 DOF
    ajRevolute    ## 1 DOF rotation about unit axis
    ajPrismatic   ## 1 DOF translation along unit axis
    ajSpherical   ## 3 DOF quaternion (zero gimbal lock; swing-twist limits)

  ArtHandle* = object
    index*: uint32
    gen*: uint32

  ArtLimitConfig*[T: SomeFloat] = object
    enabled*: bool
    lower*: T          ## 1-DOF lower bound (rad or m)
    upper*: T          ## 1-DOF upper bound (rad or m)
    swingLimitY*: T    ## 3-DOF spherical swing cone half-angle Y (rad)
    swingLimitZ*: T    ## 3-DOF spherical swing cone half-angle Z (rad)
    twistLower*: T     ## 3-DOF spherical twist lower bound (rad)
    twistUpper*: T     ## 3-DOF spherical twist upper bound (rad)
    baumgarte*: T      ## Positional error bias fraction (default 0.2)

  ArtLinkDef*[T: SomeFloat] = object
    parent*: int32            ## -1 for root link 0; strict topological order parent < idx
    jointKind*: ArtJointKind
    axis*: Vec3[T]            ## Unit axis in link frame for revolute/prismatic
    xTree*: SpatialTransform[T] ## Fixed transform from parent frame to joint frame
    mass*: T
    com*: Vec3[T]
    inertiaCom*: Mat3[T]
    armature*: T              ## Rotor inertia I_m >= 0
    damping*: T               ## Viscous damping d >= 0
    stiffness*: T             ## Implicit spring stiffness k >= 0
    targetPos*: T             ## 1-DOF PD target position
    limit*: ArtLimitConfig[T]
    hasCollider*: bool
    shape*: ConvexShape[T]
    colliderOffset*: Transform[T]
    friction*: T
    restitution*: T
    selfCollide*: bool        ## If false, skip self-collision; adjacent parent-child always skipped

  Articulation*[T: SomeFloat] = object
    handle*: ArtHandle
    alive*: bool
    floatingBase*: bool
    links*: seq[ArtLinkDef[T]]
    # Generalized coordinates & velocities
    basePos*: Vec3[T]
    baseRot*: Quat[T]         ## World orientation of root link 0
    baseVel*: SpatialVec[T]   ## Root spatial velocity in link-0 body frame [w0; v0]
    q*: seq[T]                ## Packed: 1 T (rev/pris), 4 T (sph quat xyzw)
    dq*: seq[T]               ## Packed: 1 T (rev/pris), 3 T (sph body omega)
    tau*: seq[T]              ## Applied generalized joint torques/forces
    qOffset*: seq[int32]
    vOffset*: seq[int32]
    nQ*, nV*: int
    # Cached ABA & impulse-propagation scratch (pre-allocated in finalizeArticulation)
    xParent*, xWorld*: seq[SpatialTransform[T]]
    qWorld*: seq[Quat[T]]
    v*, c*, pA*, a*, fExt*, fImp*, dV*: seq[SpatialVec[T]]
    IA*: seq[SpatialInertia[T]]
    U1*: seq[SpatialVec[T]]
    D1*, u1*: seq[T]
    U3*: seq[array[3, SpatialVec[T]]]
    D3inv*: seq[Mat3[T]]
    u3*: seq[Vec3[T]]
    cholBase*: Cholesky6[T]
    impVisited*: seq[bool]
    impPath*: seq[int32]

proc initArticulation*[T: SomeFloat](floatingBase: bool = false; basePos = zeroVec3[T](); baseRot = identityQuat[T]()): Articulation[T]
proc addLink*[T: SomeFloat](art: var Articulation[T]; def: ArtLinkDef[T]): int32
proc finalizeArticulation*[T: SomeFloat](art: var Articulation[T])
proc forwardKinematics*[T: SomeFloat](art: var Articulation[T])
func linkWorldTransform*[T: SomeFloat](art: Articulation[T]; linkIdx: int): Transform[T] {.inline.}
func linkColliderTransform*[T: SomeFloat](art: Articulation[T]; linkIdx: int): Transform[T] {.inline.}
func linkWorldPointVel*[T: SomeFloat](art: Articulation[T]; linkIdx: int; pointWorld: Vec3[T]): Vec3[T] {.inline.}

proc computeAba*[T: SomeFloat](art: var Articulation[T]; gravity: Vec3[T]; outBaseAcc: var SpatialVec[T]; outDdq: var seq[T]; dtImplicit: T = T(0))
proc computeRnea*[T: SomeFloat](art: var Articulation[T]; gravity: Vec3[T]; baseAcc: SpatialVec[T]; ddq: openArray[T]; outBaseForce: var SpatialVec[T]; outTau: var seq[T])
proc stepArticulationSE*[T: SomeFloat](art: var Articulation[T]; gravity: Vec3[T]; dt: T; useImplicitPd: bool = true)
proc stepArticulationRk4*[T: SomeFloat](art: var Articulation[T]; gravity: Vec3[T]; dt: T)

# O(d) / O(n) Impulse Propagation (reuses Pass 2 cached U1/D1/U3/D3inv/cholBase)
proc querySpatialImpulseResponse*[T: SomeFloat](art: var Articulation[T]; linkIdx: int; fLink: SpatialVec[T]): SpatialVec[T]
proc queryJointInvMass1*[T: SomeFloat](art: var Articulation[T]; linkIdx: int): T
proc queryJointInvMass3*[T: SomeFloat](art: var Articulation[T]; linkIdx: int; jBody: Vec3[T]): T
proc queryPairSpatialInvMass*[T: SomeFloat](art: var Articulation[T]; linkA: int; fA: SpatialVec[T]; linkB: int; fB: SpatialVec[T]): T
proc applyImpulseFullTree*[T: SomeFloat](art: var Articulation[T]; linkIdx: int; fLink: SpatialVec[T])
proc applyJointImpulse1*[T: SomeFloat](art: var Articulation[T]; linkIdx: int; jScalar: T)
proc applyJointImpulse3*[T: SomeFloat](art: var Articulation[T]; linkIdx: int; jBody: Vec3[T])

proc hashArticulation*[T: SomeFloat](h: var FpStateHasher; art: Articulation[T])
```

### 3.4 `src/nim_physics/dynamics/world.nim` (Additions)
```nim
type
  ArtContactKind* = enum
    ackWorldBody       ## Articulated link vs PhysicsWorld body (static/kinematic/dynamic)
    ackArtPair         ## Articulated link vs link on same or another articulation

  ArtContact*[T: SomeFloat] = object
    kind*: ArtContactKind
    artA*: int32       ## Articulation index for link A (or -1 if ackWorldBody)
    linkA*: int32      ## Link index A (or dense bodyIdx in w.arena if ackWorldBody)
    artB*: int32       ## Articulation index for link B
    linkB*: int32      ## Link index B
    point*: Vec3[T]    ## World contact point
    normal*: Vec3[T]   ## Unit normal pointing A -> B
    t1*, t2*: Vec3[T]  ## Duff 2017 ONB tangent basis
    penetration*: T
    vn0*: T            ## Pre-solve normal velocity (for restitution)
    friction*: T
    restitution*: T
    jn*, jt1*, jt2*: T ## Accumulated impulses

  ArtLimitRow*[T: SomeFloat] = object
    artIdx*: int32
    linkIdx*: int32
    isSpherical*: bool
    jBody*: Vec3[T]    ## Unit-scaled body-frame angular Jacobian (spherical) or +/-1 in x (1-DOF)
    violation*: T      ## >= 0 when violated
    baumgarte*: T
    jAccum*: T

# Added to WorldScratch[T]:
#   artContacts*: seq[ArtContact[T]]
#   artLimits*: seq[ArtLimitRow[T]]
#   artBvhIds*: seq[int32]
#   artBvhStack*: seq[int32]
#   artDdq*: seq[T]

# Added to PhysicsWorld[T]:
#   articulations*: seq[Articulation[T]]
#   artGenCounter: uint32

proc addArticulation*[T: SomeFloat](w: var PhysicsWorld[T]; art: sink Articulation[T]): ArtHandle
proc destroyArticulation*[T: SomeFloat](w: var PhysicsWorld[T]; h: ArtHandle): bool
proc getArticulationIdx*[T: SomeFloat](w: PhysicsWorld[T]; h: ArtHandle): int {.inline.}
```

---

## 4. Frozen Numerical Invariant Gates (`ART-1 .. ART-10`)

Every gate runs for both `float32` and `float64` in `tests/test_slice12_articulations.nim`:

| Gate | Description | Pass Criteria (`f64` / `f32`) |
|---|---|---|
| **ART-1** | **ABA ↔ RNEA Identity** (fixed & floating branching trees with revolute, prismatic, spherical, fixed joints) | `max |RNEA(q, dq, ABA(q, dq, tau)) - tau| <= 1e-13` / `1e-5` (and floating base wrench residual `<= 1e-13` / `1e-5`) |
| **ART-2** | **Double Pendulum & Free-Floating Space Arm Conservation (RK4)** | 5 s double pendulum `|dE/E| <= 1e-7` (`f64`), `<= 5e-4` (`f32`); 2 s floating 3-link arm `|dP| <= 1e-6`, `|dL| <= 1e-6`, `|dE| <= 1e-6` (`f64`) |
| **ART-3** | **10,000:1 Mass-Ratio Chain Zero Stretch** | 5-link revolute chain with `m_tip / m_base = 10,000` (and reverse): internal joint position separation `== 0.0` identically (reduced-coordinate invariant) and finite state over 2 s |
| **ART-4** | **Implicit PD Servo Stability** | Stiff servo `k_p = 1e5, k_d = 1e3` at `dt = 1/60 s` settles to target within `< 1e-3 rad` with zero divergence/overshoot explosion |
| **ART-5** | **$O(d)/O(n)$ Impulse Propagation vs Dense RNEA $M^{-1}$** | Fixed, floating, and cross-branch self-collision impulse response matrices match dense $M^{-1}$ to `<= 1e-13` (`f64`) / `<= 1e-5` (`f32`) |
| **ART-6** | **1-DOF & 3-DOF Spherical Swing-Twist Limit Jacobians & Bounds** | Spherical swing/twist Jacobians (via `universal-swing-twist3d-nim`) match central finite differences to `<= 1e-8` (`f64`); driven joints stay within bounds `<= 2e-2 rad` under sustained torque |
| **ART-7** | **Elastic Floating Articulation ↔ Maximal Rigid Body Collision** | Free-space elastic (`e = 1`) impact between floating 3-link articulation and free maximal rigid body conserves total `P`, `L`, and `KE` to `<= 1e-12` (`f64`) / `<= 1e-4` (`f32`) |
| **ART-8** | **7-Link Floating Ragdoll Drop + Terrain (`StaticTriMesh` / `HeightField`) & `CompoundShape` Coupling** | 7-link articulated ragdoll drops onto static floor / heightfield / maximal box with 1-DOF + 3-DOF limits & Coulomb friction: max penetration `<= 5 mm`, settles cleanly (`KE < 1e-2 J`), zero NaNs |
| **ART-9** | **Implicit-PD Contact Sag Resistance** | Stiff-PD robot leg standing on floor under gravity retains `< 10 mm` penetration with Baumgarte enabled (verifying cached $\tilde{M}^{-1}$ impulse coupling) |
| **ART-10** | **Determinism & Zero-Alloc Audit** | `worldStateHash(step)` == `worldStateHash(stepParallel(T=1..8))` (100% bitwise identical); `nimble bench_allocs` reports `0.00 allocs/step` on `articulation_ragdolls_8`; existing zero-articulation hashes unchanged |

---

## 5. Cartograph Search, Reuse & Extraction Plan

- **Library search confirmed (Cycle 46):** Checked `.cartograph/library/universal/` (25 Nim widgets) and `.cartograph/departments/` (only `woodworking`). No Featherstone ABA, Plücker spatial algebra, or reduced-coordinate articulation widget exists yet.
- **Reused in Build Slice 12:**
  - `universal-swing-twist3d-nim` (`cg/universal_swing_twist3d_nim/src/swing_twist3d_lib.nim`) — imported directly in `articulation.nim` for 3-DOF spherical swing-twist decomposition and analytical limit Jacobians.
  - `universal-inertia3d-nim`, `universal-quat3d-nim`, `universal-onb3d-nim`, `universal-fp-state-hash-nim`, `universal-contact-manifold3d-nim` — reused via Layer 0 / Layer 2 / Layer 3 modules for link inertia, kinematics, contact tangents, manifolds, and deterministic hashing.
- **Extracted in Build Slice 12 (Cycle 47):**
  - `universal-featherstone-aba-nim` v1.0.0 — self-contained, zero-dependency generic `T: SomeFloat` widget providing 6D Plücker spatial algebra, unified fixed/floating-base $O(n)$ ABA & RNEA, implicit PD servos, $O(d)/O(n)$ impulse propagation, and SE/RK4 integrators (with full unit tests, ABA↔RNEA/impulse-$M^{-1}$/RK4 conservation tests, and offline example; validated with `cartograph validate` before `cartograph checkin`).
