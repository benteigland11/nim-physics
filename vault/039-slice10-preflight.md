# Note 039 — Build Slice 10 Pre-Flight Specification: Extended Joint Suite, Codebase Traps & Cartograph Plan

*Cycle 38 (Slot 2 — Pre-Flight Specification), 2026-12-18. Builds on Notes 037 & 038 and direct live audit of `src/nim_physics/dynamics/{joints,world}.nim` and `src/nim_physics/math/{mat3,quat,scalar}.nim`.*

## 1. Scope of Build Slice 10 (Cycle 39)

Deliver the full extended joint suite on top of `TGS_Soft` (4 substeps, per-substep lever-arm refresh, Ross Nordby / Catto soft coefficients, `float32` and `float64`, zero steady-state heap allocations, bitwise `step` / `stepParallel` identity):

1. **`jkWeld`** — 6-DOF fixed joint with exact **6×6 Schur-complement** linear+angular block (`S = K_ll - C^T K_aa^-1 C`), world-space exact `rotVec(cB · conj(q0) · conj(cA))` error, mass-independent sag.
2. **`jkPrismatic`** — 1-DOF slider with exact **5×5 Schur-complement** (2×2 perpendicular linear block on `duffOnb(a)` + 3×3 world-space angular lock), **speculative** unilateral axial limits + `useBias = false` relaxation, and axial velocity motor / position servo.
3. **`jkSwingTwist`** — Ragdoll cone-twist joint: 3×3 point-to-point linear block with **exact coupled soft damping** (`-impulseCoeff * K_ll^-1 * c(L)`), **Schur-coupled** unilateral swing-ellipse and twist limits using **exact analytical Jacobians** (zero iterative Newton ellipse solver, zero artificial energy gain), and `sw.w >= 0.05` near-180° singularity guard.
4. **Motors & Position Servos** — Unified `JointMotorMode` (`jmmVelocity`, `jmmServo`) with independent `servoHertz`, `servoDampingRatio`, and `maxMotorForce` / `maxMotorTorque` clamping on `jkPrismatic` and `jkHinge` (and optional twist motor/servo on `jkSwingTwist`).
5. **Breakable Joints** — Substep-invariant frame-averaged force `|∑_s λ_s| / dt` and torque `|∑_s τ_s| / dt` evaluated in `finishStepPostSolve`, waking connected bodies, re-enabling `collideConnected` automatically, and reporting broken handles via zero-alloc `w.lastBrokenJoints`.
6. **Cartograph Extraction** — Create, validate, check in, and import `universal-swing-twist3d-nim` v1.0.0 directly from `cg/`.

## 2. Live Codebase Audit — 7 Pre-Flight Traps Caught

1. **Trap 1 — Immutable `JointState` in `warmStartOneJoint` / `warmStartJoints` (`joints.nim:187,244`):**
   - Currently `warmStartOneJoint(arena: var BodyArena[T]; j: JointState[T])` and `warmStartJoints(arena: var BodyArena[T]; joints: openArray[JointState[T]])` take immutable `j`.
   - Note 038 §2.4 requires clearing stale unilateral limit impulses (`limitImpulse = 0`, `swingLimitImpulse = 0`, `twistLimitImpulse = 0`) during warm-start whenever a limit is currently unviolated (or near the 180° singularity).
   - **Fix:** Change both signatures to `j: var JointState[T]` and `joints: var openArray[JointState[T]]`. All call sites in `world.nim` already pass mutable `w.joints` / `w[].joints[ji]`.

2. **Trap 2 — 8 Distinct Substep Loops in `world.nim` for Breakable Impulse Accumulation:**
   - `world.nim` runs the substep solver in **8** places:
     1. `step` -> `soCanonical` (`world.nim:1061–1078`)
     2. `step` -> `soColoredScalar` (`world.nim:1082–1099`)
     3. `step` -> `soColoredSimd` wide-4 (`world.nim:1105–1122`)
     4. `step` -> `soColoredSimd` scalar fallback (`world.nim:1127–1144`)
     5. `stepParallel` -> `islandTaskWorker` (`world.nim:1386–1415`, per-island)
     6. `stepParallel` -> `substepTeamWorker` (`world.nim:1335–1367`, `tid == 0`)
     7. `stepParallel` -> single-island `soCanonical` (`world.nim:1652–1666`)
     8. `stepParallel` -> single-island serial color fallback (`world.nim:1689–1710`)
   - Frame-averaged breakable force `|∑_s λ_s| / dt` requires resetting `frameLinImpulse = 0`, `frameAngImpulse = 0` once in `prepareJoints` and accumulating the solved substep total impulse at the **end of every substep** (after relaxation) in **all 8 loops** (`accumulateOneJointSubstepImpulse` inside `islandTaskWorker` so parallel islands never touch another island's joints, `accumulateJointSubstepImpulses` in the other 7).

3. **Trap 3 — Reference Rotation `q0` Capture at `addJoint` Time (`world.nim:295`):**
   - Pure `*JointDef` constructors only receive `BodyHandle`s, not body rotations.
   - **Fix:** Add `localFrameA*, localFrameB*, refRot*: Quat[T]` and `autoRefRot*: bool` to `JointDef[T]`. Set `autoRefRot = true` by default in `weldJointDef` and `prismaticJointDef` (and `false` in `swingTwistJointDef`, where `localFrameA`/`localFrameB` directly define the cone/twist axes so `q_rel = conj(cA) * cB`). In `addJoint(w, def)`, if `def.autoRefRot` and both bodies are live, compute `cA = qA * def.localFrameA`, `cB = qB * def.localFrameB`, set `refRot = normalize(conj(cA) * cB)`, and clear `autoRefRot = false`.

4. **Trap 4 — `mat3.inverse` Silent Zero Cutoff vs `joints.nim` Determinant Guard (`mat3.nim:60`, `joints.nim:329`):**
   - `mat3.nim:60` returns `zeroMat3[T]()` whenever `abs(det) <= eps[T]() * eps[T]()` (`1.42e-14` in `float32`), whereas `joints.nim:329` guards with `abs(det) > eps[T]()^3` (`1.7e-21` in `float32`). For heavy bodies (`I >= 41,000 kg·m²` in `f32`), `det(K_aa) <= 1.42e-14` passes the guard and silently receives `zeroMat3`.
   - **Fix:** Add scale-invariant `invertSym3x3[T](m: Mat3[T]): tuple[inv: Mat3[T], ok: bool]` in `joints.nim` (scale by `s = max(|m00|, |m11|, |m22|)`, invert the O(1)-scaled matrix with `abs(detScaled) > eps[T]() * T(1e-3)`, multiply by `1/s`), plus `invertSym2x2[T](k11, k12, k22: T)` for the 2×2 Prismatic Schur complement `S`.

5. **Trap 5 — Sleeping Bodies + Runtime Motor/Servo Mutators & Break Events (`joints.nim:259`, `world.nim:676`):**
   - `solveOneJoint` early-returns when both bodies are sleeping.
   - **Fix:** Provide `setJointMotor`, `setJointServo`, `setJointLimits`, and `setJointBreakThresholds` on `PhysicsWorld[T]`, each validating `(index, gen, alive)` and calling `w.wakeBody(bodyA); w.wakeBody(bodyB)`. In `finishStepPostSolve`, evaluate break thresholds **before** sleeping (step 7) and wake both bodies whenever a joint breaks.

6. **Trap 6 — Backwards Compatibility for `jkHinge` (`joints.nim:350–407`):**
   - Keep existing `jkDistance`, `jkBallSocket`, and `jkHinge` angular alignment & limit behavior intact so all existing `tests/test_dynamics.nim` assertions remain green without regression; extend `jkHinge` cleanly with optional `jmmServo` motor mode and breakable impulse accumulation.

7. **Trap 7 — Zero-Alloc Break Event Reporting & Slot Reuse (`world.nim:296,579`):**
   - `addJoint` reuses slots where `not alive`.
   - **Fix:** Add `lastBrokenJoints*: seq[JointHandle]` to `PhysicsWorld[T]` (pre-reserved in `reserveScratch`, `setLen(0)` at start of `step`/`stepParallel`). When a joint exceeds `breakForce` or `breakTorque` in `finishStepPostSolve`, set `j.broken = true`, `j.alive = false`, append `JointHandle(index: uint32(ji), gen: j.gen)` to `w.lastBrokenJoints`, and wake both bodies. Setting `j.alive = false` automatically re-enables collision between the previously joined bodies in `evalNarrowPairMulti` (`world.nim:579`) on the next frame and removes the joint from islands and solver.

## 3. Frozen Build Slice 10 APIs & Flat Memory Layout

### 3.1 `src/nim_physics/dynamics/joints.nim`

Keep `JointDef[T]` and `JointState[T]` flat value objects (no `case` variants, no `seq` fields -> 0 heap allocs, ARC-trivial).

```nim
type
  JointKind* = enum
    jkDistance
    jkBallSocket
    jkHinge
    jkPrismatic
    jkWeld
    jkSwingTwist

  JointMotorMode* = enum
    jmmVelocity
    jmmServo

  JointDef*[T: SomeFloat] = object
    kind*: JointKind
    bodyA*, bodyB*: BodyHandle
    localAnchorA*, localAnchorB*: Vec3[T]
    localAxisA*, localAxisB*: Vec3[T]
    localRefA*, localRefB*: Vec3[T]
    localFrameA*, localFrameB*: Quat[T]  # default identityQuat[T]()
    refRot*: Quat[T]                     # q0 = conj(cA)*cB for weld/prismatic
    autoRefRot*: bool                    # true -> captured in addJoint from live poses
    restLength*: T
    hertz*: T
    dampingRatio*: T
    enableLimit*: bool
    lowerAngle*, upperAngle*: T          # hinge angle limits (rad)
    lowerTranslation*, upperTranslation*: T # prismatic axial limits (m)
    enableSwingLimit*: bool              # swing-twist elliptical cone
    swingLimitY*, swingLimitZ*: T        # half-cone angles (rad), > 0
    enableTwistLimit*: bool              # swing-twist twist limits
    twistMin*, twistMax*: T              # rad, twistMin <= twistMax
    enableMotor*: bool
    motorMode*: JointMotorMode           # default jmmVelocity
    motorSpeed*: T                       # target speed (rad/s or m/s)
    motorTarget*: T                      # servo target (rad or m)
    maxMotorTorque*: T                   # hinge/twist max torque (N·m) or prismatic max force (N)
    maxMotorForce*: T                    # prismatic max force (N); if 0, falls back to maxMotorTorque
    servoHertz*: T                       # default T(5.0)
    servoDampingRatio*: T                # default T(1.0)
    breakForce*: T                       # <= 0 means unbreakable (N)
    breakTorque*: T                      # <= 0 means unbreakable (N·m)
    collideConnected*: bool

  JointState*[T: SomeFloat] = object
    alive*: bool
    broken*: bool
    gen*: uint32
    def*: JointDef[T]
    idxA*, idxB*: int32
    # Per-substep warm-started impulses
    distImpulse*: T
    linImpulse*: Vec3[T]                 # world 3D (ball/hinge/weld/swingTwist) or (n1, n2, 0) (prismatic)
    angImpulse*: Vec3[T]                 # world 3D (weld/prismatic)
    angImpulse1*, angImpulse2*: T        # hinge 2-DOF alignment
    motorImpulse*: T                     # hinge/prismatic/twist motor or servo
    limitImpulse*: T                     # hinge/prismatic axial limit
    swingLimitImpulse*: T                # swing-twist unilateral swing limit (<= 0)
    twistLimitImpulse*: T                # swing-twist unilateral twist limit (>= 0 min, <= 0 max)
    # Frame-accumulated impulses for substep-invariant breakable joints
    frameLinImpulse*: Vec3[T]
    frameAngImpulse*: Vec3[T]
    lastForce*: T                        # |frameLinImpulse| / dt
    lastTorque*: T                       # |frameAngImpulse| / dt
```

**New constructors & helpers in `joints.nim`:**
- `quatFromTwistAxis*[T: SomeFloat](twistAxis: Vec3[T]): Quat[T]` — builds right-handed orthonormal frame `(x=twistAxis, y=n1, z=n2)` via `duffOnb` (fixing handedness if `dot(cross(a, n1), n2) < 0`) and converts to unit `Quat[T]`.
- `weldJointDef*[T: SomeFloat](bodyA, bodyB: BodyHandle; localAnchorA, localAnchorB: Vec3[T]; localFrameA = identityQuat[T](); localFrameB = identityQuat[T](); hertz = T(30.0); dampingRatio = T(1.0); breakForce = T(0); breakTorque = T(0); collideConnected = false): JointDef[T]`
- `prismaticJointDef*[T: SomeFloat](bodyA, bodyB: BodyHandle; localAnchorA, localAnchorB, localAxisA: Vec3[T]; hertz = T(30.0); dampingRatio = T(1.0); enableLimit = false; lowerTranslation = T(0); upperTranslation = T(0); enableMotor = false; motorMode = jmmVelocity; motorSpeed = T(0); motorTarget = T(0); maxMotorForce = T(0); servoHertz = T(5.0); servoDampingRatio = T(1.0); breakForce = T(0); breakTorque = T(0); collideConnected = false): JointDef[T]`
- `swingTwistJointDef*[T: SomeFloat](bodyA, bodyB: BodyHandle; localAnchorA, localAnchorB: Vec3[T]; localFrameA = identityQuat[T](); localFrameB = identityQuat[T](); hertz = T(30.0); dampingRatio = T(1.0); enableSwingLimit = true; swingLimitY = T(PI / 4.0); swingLimitZ = T(PI / 4.0); enableTwistLimit = true; twistMin = T(-PI / 6.0); twistMax = T(PI / 6.0); enableMotor = false; motorMode = jmmVelocity; motorSpeed = T(0); motorTarget = T(0); maxMotorTorque = T(0); servoHertz = T(5.0); servoDampingRatio = T(1.0); breakForce = T(0); breakTorque = T(0); collideConnected = false): JointDef[T]`
- `accumulateOneJointSubstepImpulse*[T: SomeFloat](arena: BodyArena[T]; j: var JointState[T])`
- `accumulateJointSubstepImpulses*[T: SomeFloat](arena: BodyArena[T]; joints: var openArray[JointState[T]])`

### 3.2 `src/nim_physics/dynamics/world.nim` Additions

- Field on `PhysicsWorld[T]`: `lastBrokenJoints*: seq[JointHandle]` (pre-reserved in `reserveScratch`, cleared at start of `step`/`stepParallel`).
- Queries:
  - `isJointAlive*[T: SomeFloat](w: PhysicsWorld[T]; h: JointHandle): bool`
  - `isJointBroken*[T: SomeFloat](w: PhysicsWorld[T]; h: JointHandle): bool`
  - `jointForce*[T: SomeFloat](w: PhysicsWorld[T]; h: JointHandle): T`
  - `jointTorque*[T: SomeFloat](w: PhysicsWorld[T]; h: JointHandle): T`
- Mutators (each validates handle & wakes both bodies):
  - `setJointMotor*[T: SomeFloat](w: var PhysicsWorld[T]; h: JointHandle; enable: bool; speed: T; maxEffort: T): bool`
  - `setJointServo*[T: SomeFloat](w: var PhysicsWorld[T]; h: JointHandle; enable: bool; target: T; maxEffort: T; hertz: T = T(5.0); dampingRatio: T = T(1.0)): bool`
  - `setJointLimits*[T: SomeFloat](w: var PhysicsWorld[T]; h: JointHandle; enable: bool; lower, upper: T): bool`
  - `setJointBreakThresholds*[T: SomeFloat](w: var PhysicsWorld[T]; h: JointHandle; breakForce, breakTorque: T): bool`

### 3.3 Solver Equations Frozen From Note 038

- **Weld (6×6 Schur):** `K_aa = iIA + iIB`, `K_ll = buildPointToPointMassMatrix(...)`, column `j` of `C` (3×3) is `c_j = iIA * (rA × e_j) + iIB * (rB × e_j)` (note: `C^T L = (iIA * L) × rA + (iIB * L) × rB`, sign checked in Note 038 §2.1: `vRel = vB + ωB×rB - vA - ωA×rA`, so angular impulse `L` produces `ΔvRel = (iIB*L)×rB + (iIA*L)×rA`, and linear impulse `P` produces `ΔωRel = iIB*(rB×P) + iIA*(rA×P)`, confirming `C_ji = e_j · ((iIA*e_i)×rA + (iIB*e_i)×rB) = (rA×e_j)·(iIA*e_i) + (rB×e_j)·(iIB*e_i)` — symmetric!). Eliminate `x_a` via `K_aa^-1`, solve `S x_l = b_l` with `S = K_ll - C^T U`, then `dP = x_l - impulseCoeff * linImp`, `dL = x_a - impulseCoeff * angImp`.
- **Prismatic (5×5 Schur + Speculative Limits + Motor/Servo):**
  - `a = normalize(rotate(cA, x̂))`, `(n1, n2) = duffOnb(a)`.
  - 2×2 `K_ll`, 3×3 `K_aa = iIA + iIB`, 3×2 coupling `C = [c1, c2]` with `c_j = iIA*(rA×n_j) + iIB*(rB×n_j)`, 2×2 Schur `S = K_ll - C^T U`.
  - Axial coordinate `s = dot((pB + rB) - (pA + rA), a)`.
  - Speculative limits (Note 038 §2.4): warm-start `limitImpulse` ONLY if currently violated (`s <= lower` or `s >= upper`), else reset to `0`; velocity pass uses soft bias when violated and hard speculative bias `err / h` (`massCoeff = 1, impulseCoeff = 0`) when unviolated; relaxation pass (`useBias = false`) solves ONLY currently violated limits with `bias = 0, massCoeff = 1, impulseCoeff = 0`.
  - Motor (`jmmVelocity`): `dL = -(vn - motorSpeed) / kAxis`, clamp accumulated `motorImpulse ∈ [-maxF*h, maxF*h]`.
  - Servo (`jmmServo`): `sSoft = computeSoftCoeffs(servoHertz, servoDampingRatio, h)`, `dL = -sSoft.massCoeff * (vn + sSoft.biasRate * (s - motorTarget)) / kAxis - sSoft.impulseCoeff * motorImpulse`, clamp to `[-maxF*h, maxF*h]` (when `useBias = false`, solve with `bias = 0, massCoeff = 1, impulseCoeff = 0` or skip servo bias).
- **Swing-Twist (Exact Analytical Jacobians + Schur-Coupled Unilateral Limits + Coupled Soft Damping):**
  - `cA = qA * localFrameA`, `cB = qB * localFrameB`, `qRel = conj(cA) * cB`, `(sw, tw, nearSing) = swingTwistDecompose(qRel)`.
  - Warm start: apply `linImpulse`; if swing violated (`C_sw > 0`) and `not nearSing`, apply `a_sw * swingLimitImpulse`, else reset `swingLimitImpulse = 0`; if twist violated (`τ < twistMin` or `τ > twistMax`) and `not nearSing`, apply `a_tw * twistLimitImpulse`, else reset `twistLimitImpulse = 0`; apply twist motor if enabled.
  - Linear 3×3 block with exact coupled soft damping: `L_ang = totalActiveAngImpulse`, `cL = cross(iIA * L_ang, rA) + cross(iIB * L_ang, rB)`, `dP = -(K_ll^-1 * ((vRel + bias) * massCoeff + cL * impulseCoeff)) - linImpulse * impulseCoeff`.
  - Each active unilateral angular limit row (`a_sw` with `λ <= 0`, `a_tw` with `λ >= 0` at min or `λ <= 0` at max): `cVec = cross(iIA * a, rA) + cross(iIB * a, rB)`, `kInvC = K_ll^-1 * cVec`, `kEff = max(dot(a, (iIA + iIB) * a) - dot(cVec, kInvC), T(1e-6) * kAngRaw)`; apply `applyAng(a * dImp)` AND `applyLin(-kInvC * dImp)` simultaneously, updating `linImpulse += -kInvC * dImp`.

## 4. Cartograph Reuse & Extraction Spec

- **Library Audit (Cycle 38):** Re-verified `.cartograph/departments/` (only `woodworking`; no physics department) and `.cartograph/library/universal/` (23 Nim widgets; no swing-twist or joint widget exists).
- **Reuse:** `universal-quat3d-nim` / `math/quat.nim`, `universal-onb3d-nim` (`duffOnb`), `universal-fp-state-hash-nim` (`worldStateHash`).
- **Extract in Cycle 39 — `universal-swing-twist3d-nim` v1.0.0:**
  - Scaffold: `cartograph create swing-twist3d --domain universal --language nim`
  - Zero external dependencies, zero widget-to-widget imports, generic `T: SomeFloat`.
  - Public API in `cg/universal_swing_twist3d_nim/src/swing_twist3d_lib.nim`:
    - `StVec3*[T: SomeFloat]`, `StQuat*[T: SomeFloat]`
    - `SwingTwistDecomp*[T: SomeFloat] = object { swing*, twist*: StQuat[T]; nearSingularity*: bool }`
    - `SwingTwistJac*[T: SomeFloat] = object { axisLocal*: StVec3[T]; scale*: T; violation*: T; active*: bool; nearSingularity*: bool }`
    - `rotVec*[T: SomeFloat](q: StQuat[T]): StVec3[T]` — exact canonicalized quaternion logarithm (`2 * atan2(|v|, w) * v̂`, Taylor branch near 0).
    - `swingTwistDecompose*[T: SomeFloat](q: StQuat[T]; singTol: T = T(0.05)): SwingTwistDecomp[T]` — twist about local `+X`, double-cover canonicalized (`w >= 0`), minimal-twist fallback at `s < eps`.
    - `swingTwistAngles*[T: SomeFloat](sw, tw: StQuat[T]): tuple[swing, twist: T]`
    - `twistLimitJacobian*[T: SomeFloat](sw: StQuat[T]; singTol: T = T(0.05)): SwingTwistJac[T]` — exact `J_tw = (1, s_z/s_w, -s_y/s_w)`.
    - `swingEllipseLimit*[T: SomeFloat](sw: StQuat[T]; swingLimitY, swingLimitZ: T; singTol: T = T(0.05)): SwingTwistJac[T]` — exact quaternion ellipse `C_sw = (s_y/a_y)² + (s_z/a_z)² - 1` and analytical gradient `J_sw`.
  - Validate with `cartograph validate cg/universal_swing_twist3d_nim`, check in with `cartograph checkin`, and import directly in `src/nim_physics/dynamics/joints.nim` via `from ../../../cg/universal_swing_twist3d_nim/src/swing_twist3d_lib as st_w import nil`.

## 5. Tightened Numerical Verification Gates (`JX-1`..`JX-10`)

All gates run for **both `float32` and `float64`** in `tests/test_slice10_extended_joints.nim` (plus full `nimble test` under Debug, `-d:release --mm:arc`, and `-d:release --mm:orc`):

| Gate | Scenario | Pass Criterion (`f32` & `f64`) |
|---|---|---|
| **JX-1** | Weld 6×6 Schur cantilever (`m ∈ {1, 10, 100} kg`, 10 s, 60 Hz) + free tumbling welded pair (10 s) | `maxSep < 5e-4 m`, `maxAng < 1e-4 rad`, mass-independence spread `< 1e-4` rel (f32) / `< 1e-5` (f64); tumbling `|ΔL|/|L0| < 1e-4` |
| **JX-2** | Prismatic 5×5 Schur vertical lateral kick (`3 m/s` + spin, 30 Hz, 2 s) + horizontal speculative limits (`±0.5 m`, `v0 = 4 m/s`) | Lateral: `maxPerp < 5e-3 m`, late `< 1e-6 m`, `maxAng < 3e-3 rad`; Speculative limit: `maxX <= 0.5005 m`, `minAfterHit >= 0.4995 m`, `|finalVx| < 1e-3 m/s` |
| **JX-3** | Prismatic velocity motor (`1.5 m/s`), prismatic servo (`0.4 m`), hinge servo (`π/4 rad`) | Motor `1.5 ± 1e-3 m/s`, servo `0.4 ± 1e-3 m` (`maxX <= 0.405 m`), hinge servo `π/4 ± 2e-3 rad`, effort clamped to `maxEffort` |
| **JX-4** | Swing-twist decomposition (10k random quats) + central FD Jacobian check at `50°` swing, `80°×20°` ellipse | Recon `< 1e-5` (f32) / `< 1e-13` (f64); FD error `< 1e-4` (f32) / `< 1e-7` (f64) |
| **JX-5** | Swing-twist `6 m/s` kick (`45×45`, `60×25`, `80×20`) & `scGrav` `80°×20°` (`E0 = 0`, 10 s, 30 Hz) | Kick: `maxSep < 8e-3 m`, `swExc < 3.5°`, `twExc < 2.0°`; `scGrav`: `maxSep < 2e-3 m`, `swExc < 3.0°`, `twExc < 2.0°`, `maxE <= E0 + 1e-3 J`; `f32`/`f64` agree within `0.1°` |
| **JX-6** | Near-180° singularity (`170°×170°` cone, `14 m/s` kick + exact `180°` decompose input) | Zero NaN/Inf, `swExc < 5°`, `twExc < 2°`, exact `180°` returns unit quats with `nearSingularity == true` |
| **JX-7** | Breakable weld static (`1 kg`) & impact (`Δv = -2 m/s`) across `substeps ∈ {2, 4, 8}` + cantilever breakable torque | Static `9.810 ± 0.01 N`, impact `129.81 ± 0.5 N` across all substep counts; breaks below & survives above; `lastBrokenJoints` records exact handle; broken bodies wake & re-collide |
| **JX-8** | Determinism: multi-island ragdoll + prismatic + weld + breakable scene | `worldStateHash(step) == worldStateHash(stepParallel(4))` (100% bitwise identical) |
| **JX-9** | Steady-state heap allocations on multi-joint scene after `reserveScratch` | `0.00 allocs/step` |
| **JX-10** | Cartograph widget `universal-swing-twist3d-nim` | `cartograph validate` + `cartograph checkin` pass; imported directly from `cg/` by `joints.nim` |

## 6. Execution Checklist for Cycle 39 (Slot 3 — Build Slice 10)

1. Create, implement, validate, and check in `universal-swing-twist3d-nim` via Cartograph.
2. Update `src/nim_physics/dynamics/joints.nim` (importing `st_w` from `cg/universal_swing_twist3d_nim`, fixing Traps 1, 4, 6).
3. Update `src/nim_physics/dynamics/world.nim` (fixing Traps 2, 3, 5, 7 across all 8 substep loops).
4. Write `tests/test_slice10_extended_joints.nim` covering `JX-1..JX-10` for `float32` and `float64`.
5. Run `nimble test` (Debug, `-d:release --mm:arc`, `-d:release --mm:orc`), record measured numbers in `vault/040-slice10-build-results.md`, update `INDEX.md`, `ARCHITECTURE.md`, `OPEN_QUESTIONS.md`, and increment `cycle` & `builds_completed` in `CYCLE_STATE.json`.
