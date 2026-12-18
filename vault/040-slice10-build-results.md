# Note 040 — Build Slice 10 Results: Extended Joint Suite & `universal-swing-twist3d-nim`

*Cycle 39 (Slot 3 — Build Slice 10), 2026-12-18. Builds on Notes 037, 038, and 039.*

## 1. What Was Built

1. **Cartograph Widget Extraction (`universal-swing-twist3d-nim` v1.0.0):**
   - Created via `cartograph create swing-twist3d --domain universal --language nim`, validated cleanly with `cartograph validate cg/universal_swing_twist3d_nim`, and checked in via `cartograph checkin`.
   - Zero external dependencies, zero widget-to-widget imports, generic `T: SomeFloat` (`float32` and `float64`).
   - Exports `rotVec`, `swingTwistDecompose` (double-cover canonicalized, minimal-twist fallback at 180°), `swingTwistAngles`, `twistLimitJacobian` (exact analytical `J_tw = (1, s_z/s_w, -s_y/s_w)`), and `swingEllipseLimit` (exact quaternion ellipse `C_sw = (s_y/a_y)^2 + (s_z/a_z)^2 - 1` and analytical gradient `J_sw`), with `singTol = 0.05` near-180° singularity guard.
   - Imported directly from `cg/universal_swing_twist3d_nim/src/swing_twist3d_lib` by `src/nim_physics/dynamics/joints.nim`.

2. **Extended Joint Suite (`src/nim_physics/dynamics/joints.nim`):**
   - **`jkWeld`:** 6-DOF fixed joint with exact **6×6 Schur-complement** linear+angular block (`S = K_ll - C^T K_aa^-1 C`), world-space `jointRotVec(cB * conj(refRot) * conj(cA))` orientation error, and scale-invariant `invertSym3x3`.
   - **`jkPrismatic`:** 1-DOF slider with exact **5×5 Schur-complement** (2×2 perpendicular linear block on `duffOnb(a)` + 3×3 world-space angular lock, scale-invariant `invertSym2x2`), Box2D-v3-style **speculative** unilateral axial limits + `useBias = false` relaxation, and unified `JointMotorMode` (`jmmVelocity` / `jmmServo`).
   - **`jkSwingTwist`:** Elliptical cone + twist ragdoll joint using exact analytical Jacobians from `universal-swing-twist3d-nim`, **Schur-coupled** unilateral swing and twist limits, **exact coupled soft damping** (`-impulseCoeff * K_ll^-1 * c(L)`), optional twist velocity/servo motor, and near-180° singularity guard.
   - **`jkHinge`:** Preserved full backwards compatibility while adding `jmmServo` position servo mode and breakable impulse accumulation.
   - **Per-Substep World Inertia Refresh:** Extended `currentBodyPose` to refresh `invInertiaWorld` alongside `pos` and `rot` on every substep when `deltaRotVec != 0`, ensuring exact angular momentum cancellation across substeps.
   - **Pre-Flight Traps 1, 4, 6 Resolved:** Mutable `warmStartOneJoint`/`warmStartJoints` clearing stale unilateral limit impulses, scale-invariant `invertSym3x3`/`invertSym2x2`, and `jkHinge` compatibility.

3. **World Integration & Breakable Joints (`src/nim_physics/dynamics/world.nim`):**
   - **Pre-Flight Traps 2, 3, 5, 7 Resolved:**
     - `addJoint` captures `refRot = normalize(conj(cA) * cB)` automatically when `autoRefRot == true`.
     - Substep-invariant breakable impulse accumulation (`accumulateJointSubstepImpulses` / `accumulateOneJointSubstepImpulse`) wired into **all 8** substep loops (`step` canonical/coloredScalar/coloredSimd-wide4/coloredSimd-fallback, `stepParallel` `islandTaskWorker`/`substepTeamWorker`/single-island canonical/single-island color fallback).
     - `finishStepPostSolve` evaluates `|∑_s λ_s| / dt` and `|∑_s τ_s| / dt` before sleeping (preserving resting `lastForce`/`lastTorque` on sleeping joints without overwriting to zero), marks `broken = true, alive = false`, records broken handles in pre-reserved zero-alloc `lastBrokenJoints`, and wakes both bodies (automatically re-enabling `collideConnected` on the next frame).
     - Added `isJointAlive`, `isJointBroken`, `jointForce`, `jointTorque`, `setJointMotor`, `setJointServo`, `setJointLimits`, and `setJointBreakThresholds` (all waking connected bodies).

## 2. Measured Verification Results (`tests/test_slice10_extended_joints.nim`)

### Full Suite Pass Counts (All 11 Test Files)
| Build Profile | Test Files | Passed (`[OK]`) | Failed (`[FAILED]`) |
|---|---|---|---|
| Debug (`nimble test`) | 11 / 11 | **221 / 221** | **0** |
| Release ARC (`-d:release --mm:arc`) | 11 / 11 | **221 / 221** | **0** |
| Release ORC (`-d:release --mm:orc`) | 11 / 11 | **221 / 221** | **0** |
| Release ARC + `-d:nimAllocStats` (`test_slice10_extended_joints`) | 1 / 1 | **21 / 21** | **0** |

### Exact Measured Gate Numbers (`JX-1` .. `JX-10`, Release ARC)

| Gate | `float32` Measured | `float64` Measured | Criterion | Status |
|---|---|---|---|---|
| **JX-1** Weld 6×6 cantilever (1/10/100 kg) + tumbling pair | `maxSep=2.761002e-4 m`, `maxAng=0.000e+0 rad`, `spread=1.054e-7`, `|ΔL|/|L0|=2.763e-5` | `maxSep=2.761002e-4 m`, `maxAng=0.000e+0 rad`, `spread=7.854e-16`, `|ΔL|/|L0|=2.791e-5` | `sep<5e-4`, `ang<1e-4`, `spread<1e-4/1e-5`, `|ΔL|/|L0|<1e-4` | **PASS** |
| **JX-2** Prismatic 5×5 lateral kick + speculative limits | `maxPerp=9.309e-4 m`, `late=5.960e-8 m`, `maxAng=1.552e-3 rad`; `maxX=0.500000`, `minAfter=0.500000`, `finVx=0.000e+0` | `maxPerp=9.309e-4 m`, `late=2.220e-16 m`, `maxAng=1.552e-3 rad`; `maxX=0.500000`, `minAfter=0.500000`, `finVx=0.000e+0` | `perp<5e-3`, `late<1e-6`, `ang<3e-3`, `0.4995<=x<=0.5005`, `|vx|<1e-3` | **PASS** |
| **JX-3** Prismatic motor/servo + hinge servo + mutators | `motV=1.50000`, `srvX=0.40000 (max 0.40000)`, `hingeAng=0.78540` | `motV=1.50000`, `srvX=0.40000 (max 0.40000)`, `hingeAng=0.78540` | `1.5±1e-3`, `0.4±1e-3`, `π/4±2e-3`, effort clamped | **PASS** |
| **JX-4** Swing-twist 10k quats + central FD Jacobians | `maxRecon=3.076e-7`, `fdTwRel=5.225e-6`, `fdSwRel=1.224e-5` | `maxRecon=5.724e-16`, `fdTwRel=6.409e-11`, `fdSwRel=8.849e-11` | `recon<1e-5/1e-13`, `fd<1e-4/1e-7` | **PASS** |
| **JX-5** Swing-twist 6 m/s kicks + `scGrav 80×20` | Kicks: `sep=3.987e-3`, `swExc<=0.95°`, `twExc<=0.66°`; `scGrav`: `sep=4.888e-4`, `swExc=0.11°`, `twExc=0.00°`, `maxE=-0.01052 J` | Kicks: `sep=3.987e-3`, `swExc<=0.95°`, `twExc<=0.66°`; `scGrav`: `sep=4.888e-4`, `swExc=0.11°`, `twExc=0.00°`, `maxE=-0.01052 J` (`f32/f64` parity `0.0000°`) | `sep<8e-3/2e-3`, `sw<3.5°/3°`, `tw<2°`, `maxE<=1e-3`, parity `<0.1°` | **PASS** |
| **JX-6** Near-180° singularity (`170°×170°`, `14 m/s` + exact 180°) | `anyNan=false`, `sep=1.872e-2`, `swExc=0.53°`, `twExc=0.31°` | `anyNan=false`, `sep=1.872e-2`, `swExc=0.53°`, `twExc=0.31°` | No NaN/Inf, `sw<5°`, `tw<2°`, exact 180° unit + `nearSingularity=true` | **PASS** |
| **JX-7** Breakable weld static & impact (`substeps ∈ {2,4,8}`) + cantilever torque + wake/re-collide | `static=9.8100 N`, `impact=129.8100 N` for `sub=2,4,8`; breaks below & survives above; wakes & re-collides | `static=9.8100 N`, `impact=129.8100 N` for `sub=2,4,8`; breaks below & survives above; wakes & re-collides | `9.81±0.01 N`, `129.81±0.5 N`, exact handle, wake & re-collide | **PASS** |
| **JX-8** Bitwise determinism (`step == stepParallel(4)`) | `0x908f864b7ac546e6 == 0x908f864b7ac546e6` | `0x83422c0dfdbefd7d == 0x83422c0dfdbefd7d` | 100% bitwise identical | **PASS** |
| **JX-9** Steady-state allocations (`-d:nimAllocStats`) | `(allocCount: 0, deallocCount: 0)` / 30 steps (`0.00 allocs/step`) | `(allocCount: 0, deallocCount: 0)` / 30 steps (`0.00 allocs/step`) | `0.00 allocs/step` | **PASS** |
| **JX-10** Cartograph `universal-swing-twist3d-nim` | Validated, checked in v1.0.0, imported from `cg/` | Validated, checked in v1.0.0, imported from `cg/` | Validate + checkin + direct import | **PASS** |

## 3. Cartograph Widgets Searched / Reused / Extracted

- **Reused:** `universal-quat3d-nim` / `math/quat.nim`, `universal-onb3d-nim` (`duffOnb`), `universal-fp-state-hash-nim` (`worldStateHash`), `universal-fork-join-pool-nim`.
- **Extracted:** `universal-swing-twist3d-nim` v1.0.0 (`cg/universal_swing_twist3d_nim`, validated & checked in).

## 4. Findings & New Open Questions

1. **Sleeping-joint resting load preservation:** During JX-7 verification we caught that `finishStepPostSolve` would overwrite `lastForce`/`lastTorque` to `0` on frames where both joined bodies are asleep; skipping the update when both bodies are sleeping preserves the true resting static load until woken by a mutator or external impulse.
2. **Per-substep `invInertiaWorld` vs single-body implicit gyroscopic Euler:** Refreshing `invInertiaWorld` per substep in `joints.nim` ensures exact constraint angular-momentum cancellation; single-body anisotropic tumbling under `gmImplicitEuler` still carries `O(h)` rotational dissipation (`~2.8%` over 10 s at `3 rad/s`), which is a separate Layer 3 rotational-integrator topic if high-precision orbital/spacecraft rigid-body dynamics are targeted in a future slice.
3. **Next architectural candidates for Slice 11:**
   - **Featherstone Articulated Body Algorithm (ABA) / Reduced-Coordinate Articulations** (for high-mass-ratio robotics, long chains, and MuJoCo-grade engineering accuracy where maximal-coordinate TGS_Soft exhibits compliance sag).
   - **Continuous Collision Detection (TOI Conservative Advancement) for Multi-Body & Terrain + Compound Shapes** (compound convex hulls, swept TOI substepping).
   - **GPU / SIMD Wide-8 & Joint-Block Vectorization** or **Scene Serialization / Determinism Replay & Ragdoll/Vehicle Benchmarks**.
