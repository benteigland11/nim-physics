# Note 293 — Slice 74 Research: 3D Tendons, Routed Pulleys, Winches and Hill-Type Muscles

**Cycle 292 (Slot 0 — Build Slice 74 Research, Even Creative Physics Track).** Cycles 292–295; build at Cycle 295. Baseline: 3f6c60c (Slice 73). Draft only; freeze at Cycle 294.

## 1. Question

What is the smallest deterministic model of **massless 3D transmission tendons** that lets one scalar tension couple many rigid bodies through the real world `step()`? The tendon passes through body-mounted guides, wraps around moving spheres and cylinders, can become slack, and can be driven by a winch or a simplified muscle.

## 2. Why this capability

- The current `jkDistance` joint connects two anchors. Reduced-coordinate articulations, Cosserat rods (Slice 40) and mooring lines (Slice 56) exist, but a source search found no tendon, pulley or winch implementation in `src/`. Cosserat rods and mooring lines model distributed inertia, bending, sag and drag. They are heavier than needed for a taut transmission and do not provide an analytic wrapped shortest path.
- Recent creative work was mostly fluids (Slices 66, 68, 70) and variable-mass rockets (Slice 72). Tendons add a mechanical capability that compounds with existing rigid bodies, hinges (Slice 10), vehicles (winches and tow lines), rockets (deployable panels, tethered landing payloads) and fracture (cutting or rupture releases components).
- One shared Jacobian supports robotic fingers, underactuated grippers, cranes, block-and-tackle lifts, cable-driven parallel platforms and muscle-driven limbs.
- Every benchmark below has a closed form and can run through `step()`.

**Alternatives considered:** a vehicle engine/gearbox/clutch model (mentioned in Note 200) is narrower; inflatable soft bodies would overlap existing soft-body and fluid work; reduced-order tendons are more general. Fixed joint-space tendons also provide the groundwork for later gear couplings.

**Proposed v1 scope:** maximal rigid bodies (static, kinematic, dynamic); sliding via-points; one sphere or infinite cylinder between consecutive sites; optional side selection; weighted branches; fixed tendons over hinge and prismatic joints; elastic and hard tension-only laws; winch; simplified Hill muscle; rupture; snapshots.
**Deferred:** capstan friction, consecutive wrapping chains, soft-body particle attachments, and reduced-coordinate articulations (Cycle 293 checks whether articulation coupling is cheap enough to include).

## 3. Sources

All links below were fetched in this cycle. Where only metadata or an abstract was available, this is stated.

1. E. Todorov, T. Erez, Y. Tassa, "MuJoCo: A physics engine for model-based control", IEEE/RSJ IROS 2012, pp. 5026–5033. [DOI 10.1109/IROS.2012.6386109](https://doi.org/10.1109/iros.2012.6386109) (Crossref metadata).
2. MuJoCo XML Reference, tendon/spatial, tendon/fixed and spatial/pulley. [XML reference](https://mujoco.readthedocs.io/en/stable/XMLreference.html).
3. MuJoCo Modeling, Tendon wrapping and Capstan friction. [Modeling](https://raw.githubusercontent.com/google-deepmind/mujoco/main/doc/modeling.rst). MuJoCo Modeling, Muscles. [Muscles](https://mujoco.readthedocs.io/en/stable/modeling.html).
4. MuJoCo Computation, transmission section: a scalar transmission length and its gradient map actuator force to generalized force. [Computation](https://mujoco.readthedocs.io/en/stable/computation/index.html).
5. B. A. Garner and M. G. Pandy, "The Obstacle-Set Method for Representing Muscle Paths in Musculoskeletal Models", *Computer Methods in Biomechanics and Biomedical Engineering* 3(1), 2000, pp. 1–30. [DOI 10.1080/10255840008915251](https://doi.org/10.1080/10255840008915251) (Crossref metadata only; publisher page returned 403).
6. M. Millard, T. Uchida, A. Seth, S. L. Delp, "Flexing Computational Muscle: Modeling and Simulation of Musculotendon Dynamics", *Journal of Biomechanical Engineering* 135(2), 2013. [DOI 10.1115/1.4023390](https://doi.org/10.1115/1.4023390) (Crossref abstract). [OpenSim documentation](https://opensimconfluence.atlassian.net/wiki/spaces/OpenSim33/pages/53674401/Millard+2012+Muscle+Models), [OpenSim WrapSphere](https://raw.githubusercontent.com/opensim-org/opensim-core/main/OpenSim/Simulation/Wrap/WrapSphere.h).
7. A. V. Hill, "The heat of shortening and the dynamic constants of muscle", *Proc. Royal Society B* 126(843), 1938, pp. 136–195. [DOI 10.1098/rspb.1938.0050](https://doi.org/10.1098/rspb.1938.0050) (Crossref abstract).
8. A. M. Gordon, A. F. Huxley, F. J. Julian, "The variation in isometric tension with sarcomere length in vertebrate muscle fibres", *Journal of Physiology* 184(1), 1966, pp. 170–192. [DOI 10.1113/jphysiol.1966.sp007909](https://doi.org/10.1113/jphysiol.1966.sp007909) (Crossref abstract).
9. Jolt Physics, [PulleyConstraint.h](https://raw.githubusercontent.com/jrouwe/JoltPhysics/master/Jolt/Physics/Constraints/PulleyConstraint.h), [PulleyConstraintSettings docs](https://jrouwe.github.io/JoltPhysics/class_pulley_constraint_settings.html), [GearConstraint.h](https://raw.githubusercontent.com/jrouwe/JoltPhysics/master/Jolt/Physics/Constraints/GearConstraint.h).
10. Rapier, [RopeJoint](https://docs.rs/rapier3d/latest/rapier3d/dynamics/struct.RopeJoint.html) and [joint constraints guide](https://rapier.rs/docs/user_guides/python/joint_constraints/).
11. Bullet, [btGearConstraint.h](https://raw.githubusercontent.com/bulletphysics/bullet3/master/src/BulletDynamics/ConstraintSolver/btGearConstraint.h).
12. M. Macklin, M. Müller, N. Chentanez, "XPBD: Position-Based Simulation of Compliant Constrained Dynamics", Motion in Games 2016. [Paper PDF](https://matthias-research.github.io/pages/publications/XPBD.pdf), [DOI 10.1145/2994258.2994272](https://doi.org/10.1145/2994258.2994272).
13. Y. Zhang et al., "MuJoCable: Reduced-Order Surface-Routed Cable Transmission for Tendon-Driven Robots", arXiv:2609.09612, 2026. [Abstract](https://arxiv.org/abs/2609.09612) (abstract only).
14. [Capstan equation](https://en.wikipedia.org/wiki/Capstan_equation) and [Atwood's machine](https://en.wikipedia.org/wiki/Atwood%27s_machine), Wikipedia; standard analytical benchmarks.

## 4. Reference-engine approaches

| Engine | Approach | What Slice 74 takes |
|---|---|---|
| MuJoCo [2–4] | Spatial tendons pass through sites and wrap analytically around spheres and infinite cylinders. Optional side sites choose the wrapping side. Pulley elements add branches whose lengths are divided by a divisor. Fixed tendons are linear combinations of joint coordinates. Passive spring, damping, length limits and actuators are separate. Current docs also describe wrapping chains, spools and capstan friction. | Primary design: separate transmission geometry from the force law; analytic wrapping; weighted branches; keep obstacles separated by sites in v1. |
| OpenSim [5, 6] | Muscle paths wrap around geometric obstacle sets. The Millard muscle separates active force-length, force-velocity and passive force. | Use the same conceptual split for the muscle actuator, with a simpler rigid-muscle approximation. |
| Jolt [9] | `PulleyConstraint` keeps `MinDistance <= Length1 + Ratio * Length2 <= MaxDistance` for two bodies and two fixed world points. Gears couple two hinge rotations. | Defines the minimum useful pulley test; extend it to moving guides and obstacles. |
| Rapier [10] | `RopeJoint` limits the maximum distance between two bodies and applies force only when stretched. Impulse joints can close loops, unlike reduced multibody trees. | Tension-only behavior. Tendon loops are fine because the maximal world solver already supports graphs. |
| Bullet [11] | `btGearConstraint` couples angular velocities of two bodies about local axes with a ratio. | Reference for the joint-space fixed-tendon Jacobian. |
| XPBD [12] | Compliant constraints use compliance inverse to stiffness and accumulated multipliers; the multiplier gives constraint force. | Accumulate signed/projected impulses across solver iterations so compliance is iteration-consistent. Implement in the existing velocity-level TGS loop rather than adding a second engine. |
| MuJoCable [13] | Reduced-order routing over moving analytic or mesh surfaces, with directional capstan friction. Reports pulley tests with capstan-ratio error below 0.5%. | Future extension for friction and general surfaces. |

## 5. Physics and mathematical model

### 5.1 Transmission

A tendon is a scalar length `L(q)` with Jacobian `J = ∂L/∂q`, so `L̇ = J v`. For tension `τ ≥ 0`, generalized force is `Q = −τ Jᵀ`.

**Straight segments and sliding via-points.** A site is `p_i = x_b + R_b a_i`, or a fixed world point. For a straight segment from `p` to `q`, let `u = (q−p)/|q−p|`. Contributions are `−u` at `p` and `+u` at `q`. An intermediate sliding guide receives the sum of its two neighboring contributions, whose magnitude is `2 τ sin(θ/2)` for turning angle θ. If frictionless, the tension is uniform along the whole tendon. A coincident pair of sites contributes zero length and zero gradient.

**Sphere.** Center `c`, radius `R`, endpoints `A`, `B`, with `r_A = |A−c| > R`, `r_B = |B−c| > R`.
- `φ = atan2(|(A−c)×(B−c)|, (A−c)·(B−c))`.
- `β_A = acos(R/r_A)`, `β_B = acos(R/r_B)`; tangent lengths `t_A = sqrt((r_A−R)(r_A+R))`, likewise `t_B`.
- Short side: `α = φ − β_A − β_B`. Opposite side: `α = 2π − φ − β_A − β_B`.
- Wrapped length `L = t_A + t_B + R α`, following a great-circle arc. If the straight segment does not intersect the sphere and no side forces a wrap, use the straight segment.

**Infinite cylinder.** Resolve endpoints into the cylinder's local frame. Compute the same 2D path in the plane perpendicular to the axis, giving planar length `S`. With axial separation `Δz`, the geodesic is a helix: `L = sqrt(S² + Δz²)`. Tangent directions combine the planar direction scaled by `S/L` and the axial component `Δz/L`. Like MuJoCo, v1 treats cylinders as infinitely long; document this.

**Forces on a moving obstacle.** Since tangent points are stationary for path length, endpoint derivatives depend only on the departing tangent directions. If `u_A` points from `A` into the tendon, `∂L/∂A = −u_A`, and similarly for `B`. Translational and rotational invariance give the obstacle derivatives:
- `g_c = −(g_A + g_B)`
- angular derivative `g_θ = −[(A−c)×g_A + (B−c)×g_B]`.
This applies the reaction to dynamic guide bodies. For a site on body `b`, add `r × g` to that body's angular Jacobian. Merge entries for the same body before computing effective mass.

**Side selection.** Default is the shortest path. An optional side site selects one of the two routes. Store the previous wrapping plane and side to provide a deterministic fallback when the endpoints are antipodal or collinear through the center; otherwise use the existing Duff orthonormal basis. Crossing the opposite side of an obstacle is a genuine discontinuity of the default shortest path, so tests should separate it from smooth lift-off transitions.

**Weighted branches and fixed tendons.**
- `L = Σ_k w_k L_k`. For a physical 2:1 block and tackle, `w = 1/2` on the loaded branch and the corresponding force doubles. Allow signed weights only for fixed tendons.
- Fixed tendon: `L = L_offset + Σ_j c_j q_j`, where `q_j` is a hinge angle or prismatic displacement. Store unwrapped hinge angles so continuous rotation is supported. For hinge `A → B` with world axis `n`, `∂q/∂θ_B = +n`, `∂q/∂θ_A = −n` under the positive-B convention.
- Optional bilateral elastic mode applies only to fixed tendons, allowing compliant gear-like coupling. Spatial tendons remain tension-only.

### 5.2 Implicit unilateral solve

Elastic energy `U = ½ k max(L − L_0, 0)²`. Define `C = L − L_0`. For a linearized backward step, tensile impulse `Λ = h τ ≥ 0`:

`Λ = max(0, h k C + h (h k + c) J v_new)`.

Each body has inverse-mass operator `M⁻¹`. Merge Jacobian entries per body:

`W = Σ_b [ m_b⁻¹ |g_b|² + g_θ,b · I_b⁻¹ g_θ,b ]`, with zero inverse mass for static and kinematic bodies.

With accumulated impulse `Λ`, and `D = h(hk + c)`,

`ΔΛ = [J v + (h k C − Λ)/D] / [W + 1/D]`, then `Λ' = max(0, Λ + ΔΛ)`.

Apply `−(Λ' − Λ) Jᵀ`. Use the equivalent un-divided form when implementing to avoid overflow, and skip tendons with `k = c = 0`.

Hard cable `L ≤ L_max`:
- Speculative bias: `ΔΛ = [J v + (L − L_max)/h] / W`, projected onto accumulated `Λ ≥ 0`. When slack and approaching, this permits motion only up to the limit. When violated, reduce the correction with the solver's existing bias factor if Cycle 293 finds it necessary.
- Skip if `W = 0` (all bodies static or kinematic).

**Slack damping:** damping must never add compression. Disable damping while the current and predicted lengths are both below rest length. Cycle 293 should compare a projected combined law against enabling damping only for `C > 0`, because the combined formula can activate damping slightly before a slack tendon reaches its rest length.

**Integration:** solve tendons inside the TGS velocity iterations alongside contacts and joints, after `solveJoints` in `runSerialSubsteps`, and equivalently in `substepTeamWorker` and `islandTaskWorker`. A pre-solve explicit force would be easier but would fight contacts and stiff joints. Add tendon edges to island building and waking in `prepareIslandsAndColors`, including dynamic wrapping obstacles. The relaxation pass must be defined at Cycle 293/294 so elastic impulses are not double-applied.

Implicit Euler damps unresolved high-frequency motion strongly. This was visible in the prototype (§6) and should be documented; users needing accurate oscillation should reduce the substep.

### 5.3 Actuators and rupture

**Winch.** Change rest length by a rate-limited command, clamped to minimum and maximum lengths. If the measured tension exceeds the winch force limit, stop reeling in (still allow paying out). Record winch work `W_winch ≈ Σ −τ ΔL_0`, because `∂U/∂L_0 = −τ` when taut.

**Simplified Hill muscle.** A rigid contractile element in parallel with the optional passive tendon law:
- `ℓ = (L − L_T)/L_opt`, `f_L = exp(−((ℓ−1)/0.45)²)` (chosen design curve, not fitted data).
- Shortening speed `s = −L̇`. For `0 ≤ s < v_max`, `f_V = (v_max − s)/(v_max + s/a)` with `a = 0.25`; for `s ≥ v_max`, `f_V = 0`. For lengthening, `e = −s`, `f_V = 1 + (f_ecc − 1) e/(e + v_max/4)`, default `f_ecc = 1.4`. These curve constants are design defaults.
- `τ_m = F_0 · act · f_L · f_V`, always pulling, independent of the passive rest length. Disable at zero path length.
- Activation: `ȧ = (u − act)/τ`, with `u ∈ [0,1]`, `τ = τ_act` if `u > act`, else `τ_deact`. Use `τ_act = 0.01 s`, `τ_deact = 0.04 s`. Exact update for constant control: `act ← u + (act−u) exp(−h/τ)`. MuJoCo uses these default time constants but scales them with activation [3]; v1 uses the simpler piecewise-constant version.
- Linearize `f_V` with respect to velocity and solve the muscle implicitly, clamping the slope to be dissipative, to avoid reversing contraction in one step. Probe this at Cycle 293.

**Rupture.** If reported tension `|Λ|/h` (including muscle tension) exceeds `breakForce > 0`, mark the tendon broken at the end of the substep, emit an event in canonical tendon order, and wake connected bodies. No later force until removed or recreated.

### 5.4 Conservation

Frictionless internal tendon forces sum to zero, and so do their torques. External momentum changes only through static supports, kinematic bodies, contacts with the environment, or other external forces. Winches and muscles can add energy; track their work separately.

## 6. Prototype results (Cycle 292)

`vault/prototypes/cycle292_tendon_probe.nim` is a standalone Nim probe, not an engine implementation.

Run: `nim c -r --hints:off --nimcache:/tmp/s74/nimcache -o:/tmp/s74/cycle292_tendon_probe vault/prototypes/cycle292_tendon_probe.nim`

- Seeded 600 candidates, 584 valid (206 wrapped, 378 straight), both spheres and cylinders at random 3D orientations. Compared analytic endpoint and obstacle linear/angular derivatives with central differences of length.
- f64: relative length error 0 against its own reference; maximum absolute derivative error `1.125e-9`.
- f32: maximum relative length error `1.932e-7`; maximum absolute derivative error `4.539e-7`.
- Reduced 1D implicit solver: damped suspension settled at `0.0981 m` (f32 `0.09810007 m`), Atwood velocity after 1 s was `1.962000 m/s` (f32 `1.962003`), and a hard catch stopped at zero extension.
- Stiff unilateral spring (`m=1 kg`, `k=1e6 N/m`, `h=1/240 s`, initial energy `0.5 J`): implicit energy stayed ≤ initial energy. The first sample already fell to `0.02723 J`, showing strong implicit damping. Explicit symplectic Euler on a two-sided spring diverged to `x = 7.5e8 m` after 10 steps.

## 7. Validation benchmarks

Use `g = 9.81 m/s²`. Values are derived closed forms, computed in f64.

| Benchmark | Setup | Analytical result |
|---|---|---|
| B1 elastic suspension | `m=2 kg`, `k=200 N/m`, rest length `1 m` | Extension `mg/k = 0.0981 m`; tension `19.62 N`. Undamped frequency `sqrt(k/m)/(2π) = 1.591549 Hz` for small motion that stays taut. |
| B2 two free bodies | `m_1=2`, `m_2=3 kg`, same spring, prestretched, zero gravity | Reduced mass `1.2 kg`; frequency `2.054681 Hz`; center of mass unchanged. |
| B3 sphere wrap | `R=0.5`, center origin, `A=(−1, 0.3, 0)`, `B=(1, 0.3, 0)` | Short path `2.040990 m`, arc `0.415919 rad`; opposite-side path `2.623903 m`, arc `1.581746 rad`. Obstacle torque about center is zero. |
| B4 cylinder helix | `R=0.5`, axis z, `A=(−1,0,0)`, `B=(1,0,0.4)` | Arc `π/3`; planar length `2√0.75 + 0.5π/3 = 2.255650 m`; helix length `2.290842 m`. At tension `20 N`, each endpoint's axial force magnitude is `20·0.4/2.290842 = 3.492166 N`. |
| B5 sliding guide | Horizontal guide redirects tendon by 90°, tension `20 N` | Guide force magnitude `20√2 = 28.284271 N`. |
| B6 Atwood | `m_1=3`, `m_2=2 kg`, hard tendon over fixed frictionless guide or wrapped cylinder; constrain bodies to vertical lines | Acceleration `g(m_1−m_2)/(m_1+m_2) = 1.962 m/s²`; tension `2 m_1 m_2 g/(m_1+m_2) = 23.544 N`. |
| B7 block and tackle | `L = x + y/2`; counterweight `2.5 kg` descends by `x`, load `4 kg` rises by `y = x/2`, ideal hard tendon | Counterweight acceleration `(2.5g − 4g/2)/(2.5 + 4/4) = 1.401429 m/s²`; load acceleration half of that, `0.700714 m/s²`. |
| B8 rotating drum | Hinged wheel, `I=0.5 kg m²`, fixed tendon `L = L_ref + y − R θ`, `R=0.1 m`, hanging `2 kg`; sign chosen so descent unwinds | Descent acceleration `mg/(m + I/R²) = 0.377308 m/s²`; tension `18.865385 N`. Use a constant-radius fixed coupling so the real spatial tangent does not change the moment arm. |
| B9 hard catch | `1 kg` falls through `0.2 m` slack, inelastic hard tendon | `t = sqrt(0.4/g) = 0.201928 s`; speed and impulse `sqrt(0.4g) = 1.980909` (m/s and N·s); final velocity 0. With elastic `k=1000 N/m`, energy balance gives maximum extension `0.073215 m`. |
| B10 antagonistic joint | Hinged inertia `0.2 kg m²`, two fixed tendons `L_± = L_0 ± 0.05 θ`, each `k=100 N/m`, pretensioned so both stay taut | Joint stiffness `2 k r² = 0.5 N m/rad`; frequency `0.251646 Hz`. For a single 50 N tendon with moment arm `0.02 m`, torque is `1 N m`. |
| B11 muscle | Activation step `0 → 1` for `0.01 s`, then control `0` for `0.04 s` | Activation `0.632121`, then `0.232544`. At `ℓ=1`, shortening at `v_max/2`, `f_V=1/6`. |
| B12 capstan (deferred feature, reference only) | `μ=0.2` or `0.4`, wrap `π` | Tension ratio `1.874456` or `3.513586`. MuJoCo's example: 1 kg holds 3 kg when wrap exceeds `ln(3)/0.4 = 2.746531 rad`. |

Experimental context: Hill [7] measured shortening heat and dynamic constants of muscle; Gordon et al. [8] measured frog-fiber isometric tension, with a plateau at sarcomere lengths 2.05–2.2 μm. Millard et al. [6] compared three muscle models against experimental force data: for maximal activation, mean absolute errors were below 8.9%, 8.9% and 20.9% of maximum isometric force for the equilibrium, damped-equilibrium and rigid-tendon models respectively. The simplified Slice 74 muscle is therefore a control/animation model; do not claim experimental validation without importing suitable data (Cycle 293 can check availability).

## 8. Draft API sketch

New pure kernel: `src/cg/universal_tendon3d_nim/` (extracted as `universal-tendon3d-nim`), imported by `dynamics/tendon.nim`. World integration in included `dynamics/world_tendon.nim`, following Slice 72.

```nim
type
  TendonHandle* = object
    index*, gen*: uint32

  TendonSite*[T] = object
    body*: BodyHandle
    fixedToWorld*: bool
    local*: Vec3[T]          ## world position when fixedToWorld

  TendonElementKind* = enum
    teSite, teSphere, teCylinder

  TendonElement*[T] = object
    kind*: TendonElementKind
    site*: TendonSite[T]
    body*: BodyHandle        ## wrapping obstacle
    obstacleFixed*: bool
    localCenter*, localAxis*: Vec3[T]
    radius*: T
    hasSide*: bool
    side*: TendonSite[T]

  TendonBranch*[T] = object
    elements*: seq[TendonElement[T]]
    weight*: T               ## must be > 0 for spatial branches

  TendonJointTerm*[T] = object
    joint*: JointHandle      ## hinge or prismatic in v1
    coef*: T

  TendonLaw* = enum
    tlElastic, tlHard, tlBilateralElastic

  TendonDrive* = enum
    tdNone, tdWinch, tdMuscle

  TendonDef*[T] = object
    branches*: seq[TendonBranch[T]]   ## exactly one of branches / jointTerms
    jointTerms*: seq[TendonJointTerm[T]]
    offset*: T
    law*: TendonLaw
    restLength*, stiffness*, damping*, maxLength*: T
    drive*: TendonDrive
    winchMaxForce*, winchMaxRate*, minRestLength*, maxRestLength*: T
    muscleMaxForce*, optimalLength*, tendonSlackLength*, maxShorteningVel*: T
    activationTime*, deactivationTime*: T
    breakForce*: T

proc addTendon*[T](w: var PhysicsWorld[T]; def: TendonDef[T]): TendonHandle
proc removeTendon*[T](w: var PhysicsWorld[T]; h: TendonHandle): bool
proc setTendonWinch*[T](w: var PhysicsWorld[T]; h: TendonHandle; rate: T): bool   ## negative reels in
proc setTendonExcitation*[T](w: var PhysicsWorld[T]; h: TendonHandle; u: T): bool
func tendonInfo*[T](w: PhysicsWorld[T]; h: TendonHandle): TendonInfo[T]
  ## length, length rate, tension, activation, wrapped flags, broken flag
func tendonPath*[T](w: PhysicsWorld[T]; h: TendonHandle): seq[Vec3[T]] ## debug/render; allocates only on query
func brokenTendons*[T](w: PhysicsWorld[T]): lent seq[TendonHandle]
```

Provide constructors such as `tendonSite`, `tendonWorldSite`, `tendonSphere`, `tendonCylinder`, and `defaultTendonDef`, because default numeric values (especially branch weights) must not silently be zero.

Lifecycle rules:
- Validate all inputs as finite, radii > 0, stiffness/damping ≥ 0, and generational handles alive. Reject initial endpoints inside wrapping obstacles.
- Destroying a body or a referenced joint removes dependent tendons and wakes the remaining bodies.
- If an endpoint enters a wrapping obstacle during a step, record a numerical diagnostic; `tryStep` rolls back. Do not silently pass the tendon through the obstacle.
- Variable-mass CoM re-referencing (Slice 72) must shift tendon attachment and obstacle centers on that body, to preserve material attachment points.
- Storage: flat CSR-style arrays, preallocated scratch, generational handles.
- Snapshot: new `TEND` chunk, proposed subsystem bit 14 (current last bit is 13, VMAS). Save definitions, winding/unwrapped angles, activation, rest length, warm-start impulses, rupture state and ledgers. Old snapshots without the chunk load as worlds with no tendons.
- Proposed example: `examples/tendon_crane.nim`, a winch lifting a crate over a cylinder and lowering it onto a floor, where the tendon goes slack.

## 9. Draft gates

All dynamic gates run through the real `step()`, with selected cases repeated through `tryStep()` and `stepParallel()`, in **both f32 and f64**. Default `dt = 1/60`, 4 substeps. Tolerances are proposals for Cycle 294.

- **S74-1 Geometry and Jacobians:** B3, B4, B5 and seeded random orientations. Compare length with closed forms: f64 relative ≤ `1e-10`, f32 ≤ `1e-4`. Compare engine reactions over one step with the analytic wrench. Finite-difference Jacobians away from transitions: f64 absolute ≤ `1e-6`, f32 ≤ `2e-3` (coordinates normalized to a 1 m scale). Smooth straight-to-wrapped transition: length continuous within `1e-4 m`.
- **S74-2 Elastic equilibrium and oscillation:** B1 and B2 through `step()`. Settled extension error ≤ 1%. Undamped frequency error ≤ 3% at the default step; error decreases under timestep refinement. Slack tendon: zero tension exactly.
- **S74-3 Hard cables, pulleys and catch:** B6, B7, B9. Acceleration and mean tension within 2% (f64) / 3% (f32). Hard-limit violation ≤ `1e-4 m` (f64), `5e-4 m` (f32). No tendon impulse is compressive. Muscle and passive forces are reported separately if both are active.
- **S74-4 Fixed tendons and antagonism:** B8 and B10 within 2%. Run a hinge through more than 2π in each direction and verify unwrapped angle and torque signs. A fixed bilateral tendon coupling two hinges conserves virtual work: instantaneous power sums to zero within tolerance for consistent coupling.
- **S74-5 Actuation:** B11 activation error ≤ `1e-6` (f64), `1e-5` (f32). Winch lifts a 2 kg load by 0.5 m under gravity; final height and tension match `mg` after settling; winch force limit stops reeling against an anchored load. Muscle-driven hinged finger closes onto a contacted object and releases when excitation returns to zero.
- **S74-6 Conservation and free obstacle:** zero-gravity system of two or more dynamic bodies with a dynamic wrapped sphere and cylinder. Total linear and angular momentum drift relative to scale ≤ `1e-9` (f64), `1e-3` (f32) over 2 s. For passive systems, mechanical energy never exceeds initial energy by more than 1% (f64) / 2% (f32), excluding any documented positional correction; include winch work for active cases.
- **S74-7 Contacts, rupture and lifecycle:** tendon-crane scene lowers a crate onto the floor; tendon becomes slack and the crate rests. Rupture occurs once at the threshold and the released mass falls freely. Destroy body/joint, reuse slot, and stale tendon handles are safe. Attach a tendon to a draining Slice 72 compound: material attachment points remain continuous across CoM changes.
- **S74-8 Adversarial sweep:** pinned seed, both precisions. Collect all failures rather than stopping at the first.
  - Stiffness `k ∈ {0, 10, 1e3, 1e6}` N/m plus hard mode; mass ratios `1, 100, 1000`; `dt ∈ {1/30, 1/60, 1/240}`.
  - Coincident sites, near-tangent lift-off, antipodal endpoints, endpoint inside obstacle, zero-length paths, reversed paths, same body appearing repeatedly, all-static tendons, kinematic guides.
  - Fast catch at `1, 10, 100 m/s`; redundant parallel tendons; closed tendon loop; abrupt side changes.
  - NaN/Inf, negative radius, negative stiffness, zero branch weight, stale handles: rejected without mutating the world.
  - Valid cases remain finite, tension ≥ 0, and no steady-state allocations occur. Use pairwise sampling to keep runtime bounded, plus a fixed set of corner cases.
- **S74-9 f32/f64 equivalence:** repeat B1–B10 after a rigid rotation and translation. Compare f32 and f64 trajectories at moderate stiffness: normalized position difference ≤ `1e-2` over 1 s. Translate by 100 m to expose f32 cancellation; compute geometry relative to obstacle centers.
- **S74-10 Determinism, snapshots and compatibility:** bitwise identical hashes for serial `step`, `stepParallel` with 1 and 4 threads, and `tryStep`; ARC and ORC agree. Snapshot mid-wrap and mid-activation restores exactly and continues bit-identically; corrupt tendon snapshot data is rejected. Worlds without tendons reproduce existing Slice 71/73 reference hashes bit-for-bit.
- **S74-11 Performance and packaging:** zero steady-state allocations; 100 routed tendons benchmark recorded. Add sharded tests, each ≤ 60 s, within the existing full-suite budget. Extracted widget tests pass for f32/f64; `nimble install` and external import remain green.

## 10. Cartograph search

Both `.cartograph/departments` and `.cartograph/library` already existed as links; no relinking was needed. Searched 63 current widgets (excluding history) by reading `widget.json` and scanning contents, then inspected source exports, tests and examples of candidates. No widget implements tendons, pulleys, capstan friction, muscles or winches. The only department is `woodworking` (Python/OpenSCAD furniture tooling); it contains no relevant physics widget.

| Widget | Nim support | Fit |
|---|---|---|
| `universal-mooring-cable3d-nim` 1.1.0 | Pure Nim, f32/f64 | Partial. Distributed dynamic cable with tension-only XPBD segments. Reference for slack/taut behavior; not a massless wrapped transmission. |
| `universal-cosserat-rod3d-nim` 1.2.0 | Pure Nim, generic `SomeFloat` | Low. Bending/twisting rods; different physical model. |
| `universal-swing-twist3d-nim` 1.0.0 | Pure Nim, f32/f64 | Good for fixed-tendon hinge angle and twist Jacobians (`swingTwistAngles`, `twistLimitJacobian`). Needs unwrapping in the world layer. |
| `universal-featherstone-aba-nim` 1.2.0 | Pure Nim, f32/f64 | Useful only if articulation support is added: `querySpatialImpulseResponse`, `applyImpulseFullTree`, joint impulse helpers. |
| `universal-onb3d-nim` 1.0.0, `universal-quat3d-nim` 1.0.0 | Pure Nim | Direct reuse for degenerate wrapping planes and transforming attachments. |
| `universal-union-find-nim` 1.0.0 | Pure Nim | Island connectivity; prefer the existing world island path, which already merges dynamic joint edges. |
| `universal-finite-check-nim` 1.1.0, `universal-binary-codec-nim` 1.0.0, `universal-fp-state-hash-nim` 1.0.0 | Pure Nim | Direct reuse for input validation, `TEND` snapshots and determinism hashing. |
| `universal-curve-validation-nim` 1.0.0 | Pure Nim, f32/f64 | Test-only reuse for reference curves and timestep convergence order. |
| `universal-variable-mass3d-nim` 1.0.0 | Pure Nim | Indirect: world integration must preserve tendon anchors when this subsystem shifts the CoM. |

All listed widget source libraries were byte-identical to their copies under `src/cg/`, and each has tests and examples. Import from `src/cg/`; do not copy implementations. **Extraction candidate:** `universal-tendon3d-nim`, containing pure path length, wrapping, merged Jacobian and projected impulse kernels. No Cartograph library or production changes in this cycle.

## 11. Open questions for Cycles 293 and 294

- **OQ-S74-1 (Cycle 293):** Where exactly should tendon impulses enter the serial, team and island solver loops, including warm starting and the relaxation pass? Prototype an elastic and a hard tendon in the live world and check double-counting during relaxation.
- **OQ-S74-2 (Cycle 293):** Which side-selection rule gives stable homotopy for a sphere when the side site is out of plane? Test antipodal crossings and persistent history.
- **OQ-S74-3 (Cycle 293):** Compare slack-damping formulations and measure energy at slack/taut transitions. Decide whether a tendon may combine an elastic law and a hard maximum length as two rows.
- **OQ-S74-4 (Cycle 293):** Can reduced-coordinate articulation links use existing impulse-response queries for stable multi-link tendon impulses? If the cost is high, reject articulation attachments explicitly in v1 rather than treating linked bodies as independent.
- **OQ-S74-5 (Cycle 293):** Verify hinge/prismatic angle conventions against `joints.nim`, and enumerate CoM re-referencing, body destruction, sleeping and snapshot rollback hooks that must touch tendons.
- **OQ-S74-6 (Cycle 294):** Freeze API names, limits on path size, diagnostics, gates and test sharding. Decide whether capstan friction remains deferred (recommended).
- **OQ-S74-7 (Cycle 294):** Decide whether to add an external cross-check against a local MuJoCo installation, if available, and whether any experimental muscle dataset is worth adding. Neither blocks the analytical gates.
