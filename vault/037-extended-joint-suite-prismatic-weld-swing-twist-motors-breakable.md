# Note 037 — Extended Joint Suite in `TGS_Soft`: Prismatic/Slider, Weld, Swing-Twist Cone Limits, Motors/Servos & Breakable Joints

*Cycle 36 (Slot 0 — Research, synthesis, vault building), 2026-12-18. Prototype: `/tmp/c36/proto.nim` (compiled `nim c -d:release --mm:arc --path:/workspace/nim-physics/src`, Nim 2.4.4, `-ffp-contract=off` via repo `config.nims`; not committed). Full prototype log: `/tmp/c36/final_proto_output.txt`.*

## 1. Executive Summary & Design Decisions

Build Slice 4 delivered `jkDistance`, `jkBallSocket`, `jkHinge` (Note 014/016). Slice 10 queue item 1 asks for the **extended joint suite**: prismatic (slider), fixed/weld, cone-twist / swing-twist ragdoll limits, joint motors/servos, and breakable joints. This note specifies all five on top of the existing `TGS_Soft` conventions (4 substeps, per-substep warm starting, Ross Nordby / Catto soft coefficients, per-substep lever-arm refresh, 3×3 block solves).

Key findings from the empirical prototype (both `float32` and `float64`, results identical to ~4 significant digits unless noted):

1. **Weld = 3×3 point-to-point block (already in `joints.nim`) + 3×3 angular block** `K = I_A^-1 + I_B^-1` with world-space error `rotVec(q_B^c · conj(q0) · conj(q_A^c))`. Cantilever weld sag is **mass-independent** (identical for 1, 10, 100 kg): max anchor separation `2.0063e-3 m`, max angular error `3.4645e-3 rad` at 30 Hz. A free welded pair preserves angular momentum to `|ΔL|/|L0| = 3.46e-5` (f32) / `3.44e-5` (f64) over 10 s.
2. **Angular error must be expressed in world space.** My first prototype computed `conj(cA)·cB·conj(q0)` (constraint-frame error) and applied it as a world impulse: with rotated joint frames the prismatic angular lock left `0.52 rad` error. The world-space form `cB·conj(q0)·conj(cA)` fixed it. The existing hinge code sidesteps this by building axes in world space; the new weld/prismatic angular block must not.
3. **Prismatic = 2×2 perpendicular linear block + 3×3 angular lock + optional axial limit/motor/servo.** Horizontal slider with limits `±0.5 m` hit at `4 m/s`: max slide `0.51867 m` (overshoot `1.87 cm`), then rebounded to `x = -0.103 m`; perpendicular drift `2.76e-4 m`. A lateral `3 m/s` kick on a vertical slider gives a **transient** perpendicular excursion of `0.116 m` (30 Hz) / `0.0608 m` (60 Hz), settling to `3.9e-3` / `3.0e-4 m` after 2 s. More velocity iterations do not help (8 iters: `0.120 m`); more substeps help modestly (16 substeps: `0.0932 m`).
4. **Swing-twist limits MUST be warm-started.** Without warm starting the swing/twist limit impulses, a `6 m/s` lateral kick on a hanging limb (cone 45°) overshoots the cone by **`106.96°`** (max swing `151.96°`); with per-substep warm starting of the limit impulses the overshoot drops to **`12.72°`**. The existing hinge in `joints.nim` already warm-starts `motorImpulse + limitImpulse` (`warmStartOneJoint`, the `axisA * (j.motorImpulse + j.limitImpulse)` term), so the new swing/twist limit rows must do the same, reconstructing the limit axis from the current pose.
5. **Swing-twist decomposition is exact but ill-conditioned near 180° swing.** Reconstruction error ≤ `3.4e-7` (f32) / `5.6e-16` (f64) over 200,000 random unit quaternions; twist stays exact (`17.1887°` for `τ = 0.3 rad`) down to `s = 7.9e-7`. But a `1e-4` perturbation of `q.x` changes the twist by `2.29e-3 rad` at 10° from the singularity, `2.28e-1 rad` at 0.1°, and `1.71 rad` at 0.01°. At exactly 180° the twist is undefined; the minimal-twist fallback (`twist = identity`) produces a one-sample `0.300 rad` twist jump. Cone limits ≤ 90° keep ragdolls away from this region, but limit- impulse warm-start caches must be reset when the swing axis flips.
6. **Breakable joints: measure the per-substep peak `|λ| / h`, not the end-of-frame `λ`.** Static hanging weld: `|λ_last| / h = mg` exactly (`9.8100 N` for 1 kg, `98.1000 N` for 10 kg; independent of 2/4/8 substeps). But an impact `Δv = -2 m/s` gives end-of-frame force `9.810 N` (the spike is gone by the end of the frame) while the **per-substep peak** is `489.810 N` = `m|Δv|/h + mg`. An angular kick of `20 rad/s` gives end-of-frame torque `0.0000 N·m` vs per-substep peak `32.0 N·m`. Break thresholds on the end-of-frame impulse would miss impact breaks entirely.
7. **Servo (position motor)**: soft row with target, `hertz`/`zeta`, clamped to `±maxForce·h`. Target `0.8 m`: `2 Hz, ζ=1` ends at `0.79791 m` (settles to 1% in `7.750 s`); `5 Hz, ζ=1` reaches `0.80000 m` in `1.433 s`; `5 Hz, ζ=0.3` in `1.233 s`; no overshoot in any case. Velocity motor holds `1.500000 m/s`.

**Design decisions for Slice 10:**
- Add `jkPrismatic`, `jkWeld`, `jkSwingTwist` to `JointKind`; keep `JointDef`/`JointState` flat value objects (no seqs) so the joint arrays never allocate inside `step`.
- Store constraint frames `localFrameA/B` (Quat) and rest relative rotation `q0`; compute `q_rel = conj(q_A·f_A)·(q_B·f_B)` each substep from `currentBodyPose` (per-substep refresh, Note 014).
- Angular limits (hinge, prismatic, swing, twist) share one unilateral soft-row helper, and **all limit/motor impulses are warm-started each substep** (finding 4).
- Breakable joints track `peakLinImpulse`/`peakAngImpulse` = max over substeps of `|λ|/h` within the frame; break test at end of frame; `broken` joints are skipped by solve but stay alive until removed (PhysX semantics), and breaking must wake both bodies.
- Swing limit: angle-space elliptical cone (radial clamp) as default; quaternion-space ellipse (Jolt/van den Bergen) optional. They differ by ≤ `0.209°` for a `90°×30°` ellipse and are identical for circular cones.

## 2. Mathematical Formulations

Notation: bodies A, B; `r_A, r_B` world lever arms from COM to anchors (refreshed per substep); constraint frames `c_A = q_A·f_A`, `c_B = q_B·f_B`; `h` = substep duration; soft coefficients `(biasRate, massScale, impulseScale)` from `computeSoftCoeffs(hertz, ζ, h)` with `hertz ≤ 0.25/h` (60 Hz cap at 4 substeps / 60 Hz frame — measured: 120 Hz and 240 Hz settings gave identical results to 60 Hz).

Soft row update (as in existing joints): `Δλ = -massScale · K^-1 (Jv + biasRate·C) - impulseScale · λ`.

### 2.1 Weld / fixed joint (6 DOF locked)
- Linear: identical 3×3 block as ball-socket: `C_p = (x_B + r_B) - (x_A + r_A)`, `K_p = (m_A^-1 + m_B^-1) I - [r_A]× I_A^-1 [r_A]× - [r_B]× I_B^-1 [r_B]×`.
- Angular: `q_err = c_B · conj(q0) · conj(c_A)` (world frame), `C_r = rotVec(q_err)` = `θ·n̂` with `θ = 2·atan2(|v|, w)` after `w ≥ 0` canonicalization (exact, no small-angle assumption; Jolt uses the small-angle `2·vec(q)` approximation, Chappuis §2.5.1).
- `K_r = I_A^-1 + I_B^-1` (3×3 SPD), `Jv = ω_B - ω_A`. Impulse `P` applied as `ω_A -= I_A^-1 P`, `ω_B += I_B^-1 P`.
- `q0 = conj(c_A)·c_B` captured at creation.

### 2.2 Prismatic / slider (1 translational DOF free)
- Axis `â = rotate(c_A, x̂)`; perpendicular basis `(n1, n2) = duffOnb(â)` (`universal-onb3d-nim`).
- Perpendicular block (2×2): `C_i = d·n_i`, `d = (x_B + r_B) - (x_A + r_A)`; `K_ij = (m_A^-1+m_B^-1) n_i·n_j + (r_A×n_i)·I_A^-1(r_A×n_j) + (r_B×n_i)·I_B^-1(r_B×n_j)`.
- Angular lock: same 3×3 block as weld.
- Slide coordinate `s = d·â`.
- Limits: if `s < lower`: `C = s - lower`, `λ ≥ 0`; if `s > upper`: `C = s - upper`, `λ ≤ 0`; otherwise `λ = 0`. Effective mass `k = m_A^-1 + m_B^-1 + (r_A×â)·I_A^-1(r_A×â) + (r_B×â)·I_B^-1(r_B×â)`; `Jv = (v_B + ω_B×r_B - v_A - ω_A×r_A)·â`. (Matches Jolt `SliderConstraint`: 2 perpendicular linear rows + full rotation lock + axial limit/motor.)
- Velocity motor: `Δλ = -(Jv - v_target)/k`, clamp accumulated `λ ∈ [-F_max·h, F_max·h]`.
- Servo (position motor): soft row `Δλ = -massScale_s (Jv - v_target + biasRate_s (s - s_target))/k - impulseScale_s λ` with its own `(hertz_s, ζ_s)`, then clamp to `±F_max·h`.
- Warm start: apply `n1·λ_1 + n2·λ_2 + â·(λ_limit + λ_motor)` linearly and `angImp` angularly. (Prototype bug found: warm-starting `linImp` as a world vector and adding the motor impulse as an *angular* impulse made the vertical slider drift `1.01 m` and the motor reach only `0.104 m/s` instead of `1.5`.)

### 2.3 Swing-twist decomposition (twist about local X)
`q = q_swing · q_twist`, `q_swing.x = 0`, `q_twist.y = q_twist.z = 0` (van den Bergen 2016; Jolt `Quat::GetSwingTwist`):
```
if q.w < 0: q = -q                       # double-cover canonicalization
s = sqrt(q.w² + q.x²)
q_twist = (q.x/s, 0, 0, q.w/s)
q_swing = (0, (q.w·q.y - q.x·q.z)/s, (q.w·q.z + q.x·q.y)/s, s)
if s == 0: 180° rotation about an axis ⊥ X: twist undefined -> keep previous twist / twist = identity
```
Twist angle `φ = 2·atan2(q_twist.x, q_twist.w)`; swing angle `θ = 2·atan2(|（q_swing.y, q_swing.z)|, q_swing.w)`, equal to the angle between the twist axes.

### 2.4 Swing cone & twist limits (velocity level, Jolt `SwingTwistConstraintPart` pattern)
- Twist axis (world) `t = rotate(c_A · q_swing, x̂)` (= B's twist axis). Twist limit: same unilateral row as the hinge limit along `t`, clamp `λ ≥ 0` at min, `λ ≤ 0` at max.
- Swing cone, **angle-space ellipse** (default): direction `(u_y, u_z) = (q_swing.y, q_swing.z)/|·|`; boundary angle `θ_lim = 1/sqrt((u_y/θ_y)² + (u_z/θ_z)²)`; violated if `θ > θ_lim`; clamped swing = rotation of `θ_lim` about `(0, u_y, u_z)`.
- **Quaternion ellipse** (Jolt): `(q_swing.y / sin(θ_y/2))² + (q_swing.z / sin(θ_z/2))² ≤ 1`; clamp to closest point on the ellipse (closest-point-on-ellipse, Eberly; Newton with bisection safeguard), `w = sqrt(1 - y² - z²)`.
- Correction axis (Jolt): `cur = rotate(c_A·q_swing, x̂)`, `des = rotate(c_A·q_clamped, x̂)`, `axis = normalize(des × cur)`, `C = +angle(des, cur) > 0`; row solved with accumulated `λ ≤ 0` (upper-limit convention, as hinge upper limit in `joints.nim`). Prototype sign check: with `C = -angle` the limit impulse decayed to 0 and swing ran to ~180°; with `C = +angle` and `des × cur` the limit held.
- Effective mass `k = axis·I_A^-1 axis + axis·I_B^-1 axis`.
- **Warm-start the swing and twist limit impulses every substep** (finding 4), reconstructing the swing axis from the current pose.

### 2.5 Breakable joints
- Track `peakF = max_substeps |λ_lin| / h`, `peakT = max_substeps |λ_ang| / h` over the frame's bias substeps (relaxation pass excluded or included consistently — freeze in pre-flight).
- Break if `peakF > breakForce` or `peakT > breakTorque` (thresholds ≤ 0 = unbreakable). On break: mark `broken`, wake both bodies/islands, keep deterministic ordering (evaluate in joint-index order at end of frame).
- Caveat: the impact peak equals `m|Δv|/h + …`, i.e. it scales with `1/h`. Thresholds are therefore **substep-dependent for impulsive loads** (a 2-substep vs 8-substep world sees different peak forces for the same impact). Document this; an impulse-based threshold (`max |λ|` per substep compared to `breakImpulse`) is h-invariant for instantaneous impacts. Decide in pre-flight which semantics to expose (PhysX exposes force/torque).

## 3. Empirical Nim 2.4.4 ARC Prototype Measurements

All numbers below are from `/tmp/c36/final_proto_output.txt` (prototype drives the real `PhysicsWorld` arena/`integrateBodyForces`/`integrateBodyPosition`, with prototype joint solvers in the same 4-substep `TGS_Soft` schedule: warm start → 2 velocity iterations (bias) → integrate positions → relaxation).

### 3.1 Swing-twist decomposition (E1, E1b)
| Measurement | f32 | f64 |
|---|---|---|
| 200k random unit quats: max reconstruction error | `3.375e-07` | `5.551e-16` |
| max `abs(swing.x)` | `0` | `0` |
| max `abs(swingAngle - angle(x, q·x))` | `4.768e-07` | `1.110e-15` |
| `q` vs `-q` decomposition difference | `0` | `0` |
| twist for `τ = 0.3 rad`, swing `180° - 0.0001°` (`s = 7.9e-7`) | `17.1887°` (exact) | `17.1887°` (exact) |
| twist change from `+1e-4` perturbation of `q.x`, 10° from singularity | `2.2947e-03 rad` | `2.2947e-03 rad` |
| same, 1° / 0.1° / 0.01° from singularity | `2.2918e-02` / `2.2821e-01` / `1.7071e+00 rad` | `2.2918e-02` / `2.2819e-01` / `1.7066e+00 rad` |
| sweep through 180° swing with `τ = 0.3`: max twist jump | `0.3000 rad` at 180.0° (fallback sets twist = 0) | `0.3000 rad` at 180.1° |

### 3.2 Ellipse closest point & cone shape (E2)
| Measurement | f32 | f64 |
|---|---|---|
| 20,000 random queries, outside points: max on-ellipse residual | `1.192e-06` | `1.998e-15` |
| normal misalignment > `1e-3` | `0` | `0` |
| safeguarded Newton iterations (outside, 18,159 queries): mean / median / max | `8.39 / 7 / 80` (35 hit cap) | `9.77 / 8 / 80` (30 hit cap) |
| circular 60° cone: max angle-space vs quaternion-ellipse boundary difference | `0.000°` | `0.000°` |
| elliptic 90°×30° cone: max difference over azimuth | `0.209°` | `0.209°` |

The iteration cap hits are cases where the residual is already at rounding level but the `|f| < 8·eps` exit is not met; pre-flight should cap at ~12 iterations plus a fixed bisection fallback.

### 3.3 Prismatic (E3, E3b–E3d)
| Case | f32 | f64 |
|---|---|---|
| Vertical slider, lateral `3 m/s` + spin: max perp drift (30 Hz) | `1.1605e-01 m` | `1.1605e-01 m` |
| same, after 2 s | `3.881e-03 m` | `3.881e-03 m` |
| same, 60 Hz joint | `6.0846e-02 m` (late `2.980e-04`) | same |
| spin-only `(2, 1, -1) rad/s`: max perp drift | `7.8000e-04 m` | `7.8001e-04 m` |
| no disturbance: max perp drift | `1.8763e-08 m` | `7.4009e-17 m` |
| Horizontal slider, limits ±0.5, `v0 = 4 m/s`: max slide / final x | `0.51867 m` / `-0.10310 m` | `0.51867 m` / `-0.10309 m` |
| Velocity motor `1.5 m/s`, `F_max = 50 N`, 2 kg | `1.500000 m/s` | `1.500000 m/s` |
| Servo → 0.8 m: 2 Hz ζ1 / 5 Hz ζ1 / 5 Hz ζ0.3 final x | `0.79791 / 0.80000 / 0.80000` | same |
| Servo settle time to 1% | `7.750 / 1.433 / 1.233 s` | same |

### 3.4 Weld (E4)
| Case | f32 | f64 |
|---|---|---|
| Cantilever weld, 1/10/100 kg, 10 s: max anchor sep | `2.0063e-03 m` | `2.0063e-03 m` |
| same: max angular error | `3.4645e-03 rad` | `3.4645e-03 rad` |
| 10 kg cantilever, 60 Hz joint: max anchor sep | `3.7717e-04 m` | `3.7717e-04 m` |
| Free welded pair (1 kg + 3 kg) tumbling 10 s: max sep / `|ΔL|/|L0|` | `6.1723e-04 m` / `3.4615e-05` | `6.1723e-04 m` / `3.4365e-05` |

### 3.5 Swing-twist limits (E5b, E5c), hanging limb, cone + twist `[-30°, 30°]`, 10 s
| Scene | Limit warm start | f32 max swing excess | f64 max swing excess |
|---|---|---|---|
| kick 1 m/s, cone 45° | off | `-16.151°` (never reaches limit) | same |
| kick 3 m/s, cone 45° | off / on | `29.929°` / `5.469°` | same |
| kick 6 m/s, cone 45° | off / on | `106.962°` / `12.719°` | same |

Warm-started limits, four scenes (max swing excess over the angle-space boundary, degrees):

| Scene | cone | f32 angle-space | f32 quat-ellipse | f64 angle-space | f64 quat-ellipse |
|---|---|---|---|---|---|
| cone kick `6 m/s` + twist spin | 45×45 | `12.719` | `12.719` | `12.719` | `12.719` |
| | 60×25 | `13.261` | `14.099` | `13.261` | `14.099` |
| | 80×20 | `13.460` | `14.775` | `13.460` | `14.775` |
| horizontal limb falling under gravity (+z `3 m/s²`) | 45×45 | `5.597` | `5.597` | `5.597` | `5.597` |
| | 60×25 | `19.944` | `8.393` | `20.003` | `8.395` |
| | 80×20 | `20.960` | `28.595` | `35.671` | `18.791` |
| twist spin `15 rad/s` | 45×45 | `1.616` | `1.616` | `1.616` | `1.616` |
| strong lateral kick `14 m/s` | 45×45 | `28.402` | `28.402` | `28.402` | `28.402` |

Twist excess in the gravity scene is large: `7.255°` (45×45), up to `18.305°` (f32, 80×20 quat-ellipse) and `37.330°` (f64, 80×20 angle-space), with f32 and f64 diverging. Treat the gravity scene as **unresolved prototype behaviour**, not as evidence the limits work under sustained load (open question 5). The kick, twist-spin and strong-kick scenes agree between f32 and f64.

Anchor separation: unlimited swing-twist under the `6 m/s` kick matches the engine ball-socket baseline (`5.5455e-03 m`); with limits active the anchor transiently separates to `3.3256e-02 m` (limits not warm-started) and `1.0537e-01 m` (warm-started), peaking at frames 5–7 and recovering below `2e-03 m` by frame 13. Re-solving the linear block after the angular rows barely changed this (`1.0535e-01 m`). 60 Hz joints reduced it to `6.1389e-02 m`. **Open issue for Slot 1.**

### 3.6 Breakable weld (E6, E6b, E6c)
| Measurement | f32 | f64 |
|---|---|---|
| Hanging 1 kg weld, `|λ_last|/h` (2, 4, 8 substeps) | `9.8100 N` | `9.8100 N` |
| Hanging 10 kg | `98.1000 N` | `98.1000 N` |
| Threshold `0.99×` / `1.01×` weight (static load) | broke frame 0 / held | same |
| Impact `Δv = -0.5 / -1 / -2 m/s`: end-of-frame force | `9.810 N` | `9.810 N` |
| same: per-substep peak force | `129.810 / 249.810 / 489.810 N` | same |
| Angular kick `20 rad/s`: end-of-frame / substep-peak torque | `0.0000` / `32.0000 N·m` | same |
| Repeat-run checksum (swing-twist scene, 300 frames) | equal | equal |

### 3.7 Cost & size (E7, indicative single run)
| Joint | f32 ns / joint / frame | f64 ns / joint / frame |
|---|---|---|
| weld | `2093` | `2310` |
| prismatic | `3692` | `3889` |
| swing-twist | `2480` | `2745` |

`sizeof(JointState)` = 180 B (f32) / 328 B (f64); prototype `XJoint` = 248 B / 488 B (includes test-only fields). Timings are single-run wall times on the shared box, not a benchmark.

## 4. Architecture Integration Notes for `nim-physics`

- **Files:** extend `src/nim_physics/dynamics/joints.nim` (`JointKind`, `JointDef`, `JointState`, `solveOneJoint`, `warmStartOneJoint`); `world.nim` needs no scheduling change because joints are already solved per island in joint-index order (`solveOneJoint` calls in serial, island and substep team paths).
- **0.00 allocs/step:** all new state is inline in `JointState` (frames, `q0`, limit/motor/servo params, peak impulses, `broken`). No new seqs. Joint creation happens outside `step`.
- **Determinism / parallelism:** joints are island edges but not color edges (verified in `world.nim`: `colorEdges` only gets contact pairs). Islands solve joints serially in canonical joint order, so new joint kinds keep bitwise determinism across thread counts as long as break handling is done serially in joint order at frame end.
- **Generic `T: SomeFloat`:** all formulas above are written with `T`; use `arctan2`, `sqrt`, `eps[T]()`; guard `s` and axis lengths with tolerances derived from `eps(T)`.
- **Pose refresh:** use `currentBodyPose` (pos + deltaPos, deltaRotVec) for frames and anchors every substep.
- **Sleeping:** breaking a joint, changing motor targets, or enabling limits must wake the island (existing `wakeIslandOf`).

## 5. Cartograph Search, Reuse & Extraction Candidates

Searched `.cartograph/library/` (23 `universal-*` widgets; `modeling/` is woodworking/CAD) and `.cartograph/departments/` (only `woodworking`) by listing widgets and grepping `widget.json`, `src/`, `tests/`, `examples/` for `swing|twist|joint|prismatic|slider|cone|constraint|quaternion`. `cartograph trail status`: no active trail.

- **No joint, constraint, swing-twist, or ellipse widget exists.** The previously proposed `universal-soft-joints3d-nim` (Note 014 §5) was never extracted — still absent.
- **Reuse:**
  - `universal-quat3d-nim` v1.0.0 — Hamilton product, `conj`, `rotate`, `quatFromAxisAngle` (reference for the swing-twist helper; repo uses `math/quat.nim`).
  - `universal-onb3d-nim` v1.0.0 — `duffOnb` for the prismatic perpendicular basis (repo already uses `duffOnb` from `contact_cache.nim`).
  - `universal-rigid-rotation-nim` v1.0.0 — not directly needed (joint rows act on world angular velocity).
  - `universal-fp-state-hash-nim` — determinism checks for new joint scenes.
- **Extraction candidates for Build Slice 10 (Cycle 39):**
  1. `universal-swing-twist3d-nim` — swing-twist decomposition with double-cover canonicalization, twist/swing angles, angle-space and quaternion-ellipse cone clamp (safeguarded closest point on ellipse). Self-contained, generic, independently testable.
  2. `universal-soft-joints3d-nim` — soft-constraint coefficients + weld/prismatic/swing-twist row math (long-planned; extract only if it can be made dependency-free).

## 6. Preliminary Numerical Invariant Test Plan for Slice 10

All gates run for `float32` and `float64`, ARC and ORC, and bitwise across Debug/Release/`-march=native`.

- **JX-1 Weld sag:** cantilever weld 1/10/100 kg, 10 s, 30 Hz: max anchor separation `< 3e-3 m`, max angular error `< 5e-3 rad`, mass-independent within `1e-6` relative.
- **JX-2 Weld momentum:** free welded pair, 10 s, no gravity: `|ΔL|/|L0| < 1e-4`.
- **JX-3 Prismatic DOF:** horizontal slider travels freely along axis; perpendicular drift `< 1e-3 m` under gravity; angular error `< 1e-3 rad`; lateral-kick transient documented, settled drift after 2 s `< 5e-3 m`.
- **JX-4 Prismatic limits & motor:** limits ±0.5 m at 4 m/s: overshoot `< 0.03 m`; velocity motor reaches target within `1e-5 m/s`; servo reaches target within `1e-3 m` with no overshoot at ζ = 1.
- **JX-5 Swing-twist decomposition:** reconstruction error `< 1e-6` (f32) / `< 1e-14` (f64) on random quaternions; `q`/`-q` invariant; swing angle equals angle between twist axes.
- **JX-6 Cone & twist limits:** warm-started limits, `6 m/s` kick, cone 45°: max swing excess `< 15°`, max twist excess `< 2°`; final state inside limits + 1°.
- **JX-7 Limit impulse warm start regression:** existing hinge J-3 unchanged or improved.
- **JX-8 Breakable:** static load: breaks iff threshold `< mg` (0.99× breaks, 1.01× holds); impact `Δv = -1 m/s` detected by per-substep peak (peak ≈ `249.81 N`), not by end-of-frame λ; broken joint applies no impulse afterwards; both bodies awake.
- **JX-9 Determinism & allocs:** ragdoll scene with all new joint kinds: identical `worldStateHash` for `step` vs `stepParallel(T = 1, 2, 4, 8)`; `0.00 allocs/step` in `nimble bench_allocs`.

## 7. Open Questions for Slot 1 / Slot 2

1. Anchor-separation transient when swing/twist limits engage (`0.105 m` warm-started, `6 m/s` kick): investigate ordering, split linear/angular hertz, or limit-impulse ramping.
2. Prismatic limit rebound (`0.51867 m` peak, returns to `-0.103 m`): compare with speculative/soft limit formulations.
3. Break threshold semantics: force (`|λ|/h`, substep-dependent for impacts) vs impulse.
4. Singularity policy at swing ≈ 180°: temporal coherence of twist vs minimal-twist fallback.
5. Gravity-loaded horizontal-limb scene diverges between f32 and f64 and shows large twist excess (see §3.5); determine whether this is a prototype warm-start axis reconstruction issue or a genuine conditioning problem of the twist axis under load, and add a twist-under-load test.

## 8. References

- van den Bergen, G. (2016). *Rotational Joint Limits in Quaternion Space.* Game Engine Gems 3; GDC 2016 slides, "Rotational Joint Limits in Quaternion Space" (swing-twist formulas, elliptical disk clamp, Newton closest point). https://media.gdcvault.com/gdc2016/Presentations/VanDenBergen_Gino_Rotational_Joint_Limits.pdf
- Rouwe, J. *Jolt Physics* source: `SwingTwistConstraint.cpp`, `ConstraintPart/SwingTwistConstraintPart.h` (q = swing·twist, quaternion ellipse `(q.y/sin(θy/2))² + (q.z/sin(θz/2))² ≤ 1`, correction axis `desired × current`, twist axis `(constraintToWorld·q_swing)·x̂`), `Quat::GetSwingTwist`, `SliderConstraint.cpp`, `FixedConstraint.cpp`, `ConstraintPart/RotationEulerConstraintPart.h` (cites Chappuis). https://github.com/jrouwe/JoltPhysics
- Rouwe, J. (2022). Answer in "Breakable constraints", Jolt Physics Discussion #141 (use total lambda of last step; disable constraint when over threshold). https://github.com/jrouwe/JoltPhysics/discussions/141
- Coumans, E. et al. *Bullet* `btConeTwistConstraint.cpp` (swing-twist split, elliptical cone limit, twist-axis choice). https://github.com/bulletphysics/bullet3
- NVIDIA. *PhysX SDK 3.4 Documentation, Joints — Breakage* (break force/torque thresholds, broken flag, event). https://docs.nvidia.com/gameworks/content/gameworkslibrary/physx/guide/Manual/Joints.html
- Dimforge. *Rapier* `generic_joint.rs` / `JointMotor` (velocity and position motors, stiffness/damping, max force). https://github.com/dimforge/rapier
- Chou, M.-L. (2018). *Game Math: Swing-Twist Interpolation (…Sterp?)*. https://allenchou.net/2018/05/game-math-swing-twist-interpolation-sterp/
- Chappuis, D. *Constraints Derivation for Rigid Body Simulation in 3D* (rotation constraint, as cited by Jolt).
- Eberly, D. *Distance from a Point to an Ellipse / Ellipsoid.* Geometric Tools (closest-point Newton method used for the ellipse clamp).
- Catto, E. *Soft Constraints.* GDC 2011; *Solver2D* / Box2D v3 soft-step talks (soft coefficients, motors).
- Internal: Notes 006, 014, 016 (TGS_Soft, core joints, per-substep anchor refresh).
