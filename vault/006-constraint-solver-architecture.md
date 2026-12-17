# 006 — Constraint Solver Architecture: PGS vs TGS_Soft (Soft Step) vs XPBD

*Cycle 5 / Slot 1 research note (2026-12-17). Answers Backlog Item 6 (constraint solver) and Cycle 2's open question on speculative contacts vs. continuous collision detection (CCD).*

---

## 1. Question & Scope

How should `nim-physics` solve contact and joint constraints across:
1. **Real-time 3D game physics** (`float32`, 60 Hz, tall stacks, high mass ratios, resting stability, zero jitter).
2. **Engineering & scientific simulation** (`float64`, tight penetration/energy bounds, large-world coordinates, exact momentum conservation).
3. **Future soft bodies / unified constraints** (Layer 5 cloth, springs, FEM) without compromising rigid-body friction or resting stability.
4. **Memory layout compatibility** with Note 005's 3-tier hot/cold `BodyState[T]` AoS layout under Nim 2.4.4 `--mm:arc`.

---

## 2. Reference Engine & Paper Synthesis

### 2.1 Projected Gauss-Seidel / Sequential Impulses (Catto 2005, GDC 2009; Jolt Physics)
*Sources: Erin Catto, "Iterative Dynamics with Temporal Coherence" (2005), "Modeling and Solving Constraints" (GDC 2009), "Soft Constraints" (GDC 2011); Jorrit Rouwe, Jolt Physics `Docs/Architecture.md`.*
- Sequential Impulses (SI) is algebraically equivalent to Projected Gauss-Seidel (PGS) on the velocity-level Linear Complementarity Problem (LCP).
- **Warm starting** seeds each frame's accumulated impulses from the previous frame's feature-ID-matched contact cache (Note 003 §4), dramatically accelerating convergence on resting stacks.
- **Position error correction** is where PGS variants diverge:
  - **Baumgarte stabilization** adds a velocity bias `beta * sep / dt` inside the velocity solver. Cheap, but injects unphysical kinetic energy, causing bounce on overlap resolution and explosive instability under high mass ratios.
  - **Nonlinear Gauss-Seidel (NGS)** (Box2D v1/v2, Jolt's split velocity/position iterations) runs a separate nonlinear position-correction pass with pseudo-velocities after velocity integration. Prevents energy injection, but duplicates constraint setup/evaluation and remains time-step dependent.

### 2.2 Temporal Gauss-Seidel / Soft Step (`TGS_Soft`) (Catto 2024; Bepu Physics; Rapier)
*Sources: Erin Catto, "Solver2D" (`box2d.org/posts/2024/02/solver2d/`, Feb 2024) & Box2D v3.0 "Soft Step"; Ross Nordby (Bepu Physics) mass-independent soft constraint formulation; Rapier 0.19+ TGS-Soft adoption.*
- **Key insight:** Instead of running $N$ velocity iterations at full step $Delta t$, divide the step into $S$ substeps of $h = Delta t / S$ (typically $S = 4$ at 60 Hz, so $h = 1/240,	ext{s}$) **without** re-running broadphase or narrowphase.
- **Local-space contact updating:** Store contact anchors in each body's local frame and update separation each substep cheaply:
  ```
  sep = dot(pB + rB - pA - rA, n) + sep0
  ```
- **Mass-independent soft constraints (Ross Nordby / Catto 2024):** Parameterized by natural frequency $f$ (Hz) and non-dimensional damping ratio $zeta$, independent of body mass:
  ```
  omega        = 2 * pi * hertz
  a1           = 2 * zeta + omega * h
  a2           = h * omega * a1
  a3           = 1 / (1 + a2)
  biasRate     = omega / a1          # [1/s]
  massCoeff    = a2 * a3             # dimensionless
  impulseCoeff = a3                  # dimensionless
  dLambda      = -massCoeff * mEff * (vn + biasRate * sep) - impulseCoeff * lambda
  ```
  Because $h = Delta t / 4$ is 4× smaller, Nyquist allows much higher contact frequencies ($f in [30, 60],	ext{Hz}$ at $h = 1/240,	ext{s}$, well below $f_N = 120,	ext{Hz}$), yielding stiff, critically damped overlap resolution at the same cost as Baumgarte and without a separate NGS pass.
- **Relaxation pass:** After integrating positions in each substep, run one velocity pass with `bias = 0, massCoeff = 1, impulseCoeff = 0` (and do *not* re-integrate positions). This strips any residual spring energy added by soft bias, leaving resting stacks dead still.
- **`deltaPos` precision improvement (Catto 2024):** Accumulate per-frame displacement in a local `deltaPos` vector during substeps and only commit `pos += deltaPos` once at the end of the step. Eliminates catastrophic cancellation at large world coordinates.

### 2.3 Extended Position Based Dynamics (XPBD) (Macklin et al. 2016; Müller et al. 2020)
*Sources: Macklin, Müller & Chentanez, "XPBD: Position-Based Simulation of Compliant Constrained Dynamics" (MIG 2016); Müller et al., "Detailed Rigid Body Simulation with Extended Position Based Dynamics" (CGF 2020); Catto "Solver2D" (2024).*
- Solves constraints directly at the position level with compliance $alpha = 1 / k$, deriving velocities post-hoc as $v = Delta x / h$.
- **Strengths:** Unconditionally stable for soft bodies, cloth, ropes, and compliant tetrahedral meshes; very simple position projection.
- **Weaknesses for rigid bodies (confirmed by Catto 2024 and our empirical test below):**
  - Coulomb friction and restitution require awkward post-position velocity projections (Müller et al. 2020 Eq. 35), which struggle on sliding/rolling rigid stacks.
  - Naive velocity derivation `v = (pos - prevPos) / h` suffers catastrophic precision loss far from the origin in `float32` — slow bodies literally freeze in midair when $|v cdot h| < 	frac{1}{2}	ext{ULP}(x)$.

---

## 3. Empirical Comparison in Nim 2.4.4 (`--mm:arc`, `-d:release`)

To ground the solver decision in real numbers, we prototyped all four solvers in Nim 2.4.4 (`-d:release --mm:arc`) across both `float32` and `float64` on three canonical stress tests ($g = 9.81,	ext{m/s}^2$, $Delta t = 1/60,	ext{s}$, 300 steps = 5 s):
1. **10-box vertical stack** (unit cubes, 1 kg each; exact top center $y = 9.5,	ext{m}$).
2. **Heavy-on-Light 100:1 mass ratio** (100 kg box resting on a 1 kg box on a static floor).
3. **Far-from-origin slow drift** ($y_0 = 50{,}000,	ext{m}$, $v_0 = -0.05,	ext{m/s}$, 1 s, expected $Delta y = -0.05,	ext{m}$).

### 3.1 Measured Results (`float64` — equal ~8–10 constraint sweeps per step)

| Solver | 10-Box `maxPen` (m) | 10-Box `topErr` (m) | 10-Box Rest `KE` (J) | 100:1 `maxPen` (m) | 100:1 Rest `KE` (J) |
|---|---:|---:|---:|---:|---:|
| `PGS + Baumgarte` (8 it, $eta=0.2$) | 0.002590 | -0.014136 | `2.11e-27` | 0.000000* | **`1.06e+03` (blew up)** |
| `PGS + NGS` (6 vel + 2 pos) | 0.003453 | -0.019302 | `2.28e-20` | 0.014824 | `1.45e-07` |
| `TGS_Soft` (4 sub, 30 Hz, $zeta=1.0$) | 0.004970 | -0.027610 | `4.53e-28` | 0.027886 | `2.29e-13` |
| `TGS_Soft` (4 sub, 60 Hz, $zeta=1.0$) | **0.001242** | **-0.006903** | **`5.94e-29`** | **0.006972** | **`7.96e-15`** |
| `XPBD` (`deltaPos`, 4 sub, $alpha=0$) | 0.001533 | -0.007664 | `6.31e-27` | 0.016989 | `2.66e-06` |

**At step 300, PGS+Baumgarte had launched the 100 kg box +0.042 m into the air with 1,057 J of spurious kinetic energy.*

### 3.2 Far-from-Origin Precision ($y_0 = 50{,}000,	ext{m}$, $v_0 = -0.05,	ext{m/s}$, 4 substeps)

| Precision | Method | $Delta y$ after 1 s (expected -0.05 m) | Final $v$ (expected -0.05 m/s) |
|---|---|---:|---:|
| `float32` | Naive XPBD `(y - prevY)/h` | `0.000000 m` | **`0.00000 m/s` (frozen)** |
| `float32` | `deltaPos` accumulation | `0.000000 m`* | `-0.05000 m/s` (velocity preserved) |
| `float64` | Both | `-0.050000 m` | `-0.05000 m/s` (exact) |

**At 50 km in `float32`, $	ext{ULP}(50000) = 2^{-8} approx 3.9,	ext{mm}$, exceeding the full-frame displacement $0.83,	ext{mm}$; `deltaPos` still preserves velocity inside the step, while `float64` remains exact to $10^{-11},	ext{m}$.*

### 3.3 Critical Implementation Trap Caught Empirically
In our initial `TGS_Soft` prototype, applying warm-start only on substep 0 *without* distinguishing per-substep impulse ($approx m g h$) from full-step accumulated impulse ($approx m g Delta t$) caused `lambda` to accumulate 4× over the 4 substeps, over-warm-starting substep 0 of the next frame by 4× and producing `KE = 1.46e-2 J` of jitter. **Rule:** In `TGS_Soft`, store and warm-start the **per-substep** impulse $lambda_h$ (applied at the start of each substep where gravity $g cdot h$ is integrated), or scale cached full-step impulses by $1 / S$ when changing substep counts. Once fixed, resting `KE` dropped by 26 orders of magnitude to `5.94e-29 J`.

---

## 4. Architectural Decision for `nim-physics`

1. **Primary Rigid-Body & Joint Solver: `TGS_Soft` (Soft Step).**
   - Default configuration: `substeps = 4` (at 60 Hz, $h = 1/240,	ext{s}$), `contactHertz = 30..60 Hz` (default `30 Hz` for games, `60 Hz` for stiff engineering stacks, always clamped $le 0.25 / h$ for Nyquist safety), `contactDampingRatio = 1.0` (critically damped), `relaxation = true`.
   - Uses `deltaPos: Vec3[T]` and incremental orientation updates inside the substep loop, committing to `BodyState[T].pos` once per frame.
   - Eliminates the need for a separate NGS position solver while beating both `PGS+Baumgarte` (stable at 100:1 mass ratios) and `PGS+NGS` (2.8× tighter penetration and $10^7	imes$ lower resting KE at 60 Hz).
2. **Isotropic 2D Coulomb Friction & Restitution.**
   - Construct an orthonormal tangent basis $(mathbf{t}_1, mathbf{t}_2)$ from unit contact normal $mathbf{n}$ via **Duff et al. (2017)** branchless ONB (`copysign`, zero branches, no gimbal singularity).
   - Solve the two tangent impulses $(lambda_{t1}, lambda_{t2})$ jointly and clamp to the **2D Coulomb disk** $|oldsymbol{lambda}_t| le mu lambda_n$ rather than independent box bounds $|lambda_{t_i}| le mu lambda_n$. Eliminates directional $sqrt{2}$ friction bias on diagonal slides.
   - Apply restitution $v_{	ext{bounce}} = -e cdot v_{n,0}$ **only on substep 0** when $-v_{n,0} > v_{	ext{restitutionThreshold}}$ (default `1.0 m/s` in game mode; configurable to `0.0` in scientific mode) and never during the relaxation pass.
3. **Speculative Contacts vs. Continuous Collision Detection (resolves Cycle 2 open question).**
   - **Default (always on):** **Speculative contacts** handled natively inside `TGS_Soft`. When contact separation `sep > 0` (within broadphase/narrowphase speculative margin), set `bias = sep / h`, `massCoeff = 1`, `impulseCoeff = 0`. This prevents fast-moving bodies from tunneling through thin walls at zero extra narrowphase cost and zero energy gain.
   - **Opt-in (later World slice):** Per-body **linear-cast / conservative advancement CCD** (Jolt `EMotionQuality::LinearCast` model) for extreme-speed bullets/projectiles where displacement exceeds shape thickness per frame.
4. **Scientific Mode & Future Soft Bodies.**
   - **Scientific rigid-body mode:** `float64` + `TGS_Soft` (high stiffness, `restitutionThreshold = 0`) paired with Note 002's `gmSplitting` gyroscopic integrator via Strang half-step splitting around the solver velocity update.
   - **Future Layer 5 soft bodies:** Keep **XPBD (with `deltaPos`)** as a dedicated sibling solver for cloth, ropes, and deformable tetrahedral meshes, coupled to rigid bodies via impulse transfer.
5. **Memory Layout & Future SIMD Path.**
   - Operates directly on Note 005's hot `BodyState[T]` (64 B in `float32`) plus a dense per-island `SolverBody[T]` scratch buffer (`v, w, deltaPos, deltaRot, invMass, invInertiaWorld`), zero heap allocations per step under `--mm:arc`.
   - Graph-colored constraint batches (Box2D v3 model) can later gather 4/8 independent constraints into `Vec3W` SIMD lanes without changing global body storage.

---

## 5. Planned Layer 4 Solver API Spec (`src/nim_physics/solvers/`)

```nim
type
  SoftConstraintCoeffs*[T: SomeFloat] = object
    biasRate*: T
    massCoeff*: T
    impulseCoeff*: T

  SolverConfig*[T: SomeFloat] = object
    substeps*: int              # default: 4
    contactHertz*: T            # default: 30.0 (clamped <= 0.25 / h)
    contactDampingRatio*: T     # default: 1.0 (critical damping)
    maxPenetrationBias*: T      # default: 4.0 m/s
    restitutionThreshold*: T    # default: 1.0 m/s (0.0 for scientific mode)
    enableWarmStarting*: bool   # default: true
    enableRelaxation*: bool     # default: true

  ContactPointState*[T: SomeFloat] = object
    localAnchorA*, localAnchorB*: Vec3[T]
    rA*, rB*: Vec3[T]           # world-space lever arms refreshed per substep
    sep0*: T                    # initial separation (< 0 overlap, > 0 speculative)
    normalImpulse*: T           # per-substep cached impulse
    tangentImpulse1*, tangentImpulse2*: T
    normalMass*: T
    tangentMass1*, tangentMass2*: T
    restitutionBias*: T

  ContactConstraint*[T: SomeFloat] = object
    bodyA*, bodyB*: int32       # dense solver-island indices (0 = static)
    normal*, tangent1*, tangent2*: Vec3[T]
    friction*, restitution*: T
    pointCount*: int8           # 1..4
    points*: array[4, ContactPointState[T]]

func computeSoftCoeffs*[T: SomeFloat](hertz, dampingRatio, h: T): SoftConstraintCoeffs[T]
func buildOrthonormalBasis*[T: SomeFloat](n: Vec3[T]): tuple[t1, t2: Vec3[T]]
proc solveStepTgsSoft*[T: SomeFloat](
  bodies: var openArray[SolverBody[T]],
  contacts: var openArray[ContactConstraint[T]],
  gravity: Vec3[T],
  dt: T,
  cfg: SolverConfig[T]
)
```

### Numerical Invariant Test Plan (Layer 4)
- **S-1 (10-box stack rest):** 300 steps at 60 Hz ($f_c = 60,	ext{Hz}, zeta = 1.0$): `maxPen < 2 mm`, total kinetic energy `KE < 1e-6 J` (`float32`) / `1e-12 J` (`float64`).
- **S-2 (100:1 heavy-on-light stability):** 100 kg on 1 kg box, 300 steps: no blow-up, `maxPen < 10 mm`, `KE < 1e-4 J`.
- **S-3 (Restitution apex):** Free-falling sphere dropped from $h_0 = 5,	ext{m}$ onto static floor with $e = 0.8$ and `restitutionThreshold = 0`: first bounce apex within $2%$ of $h_1 = e^2 h_0 = 3.2,	ext{m}$; for $e = 0.0$, zero rebound ($v_{	ext{post}} le 10^{-4},	ext{m/s}$).
- **S-4 (Speculative anti-tunneling):** Fast sphere ($v = 100,	ext{m/s}$, radius $0.1,	ext{m}$) approaching static plane from $0.5,	ext{m}$ away at $60,	ext{Hz}$ stops cleanly at the plane without tunneling.
- **S-5 (Coulomb friction angle):** Block on inclined plane with $mu = 0.5$: remains stationary at $	heta = 25^circ < arctan(0.5) approx 26.57^circ$ and accelerates at $	heta = 28^circ$ with $a approx g(sin	heta - mucos	heta)$.
- **S-6 (Isotropic 2D friction):** Sliding block decelerated along $0^circ$ and $45^circ$ azimuths has identical stopping distance within $10^{-4}$ relative error (proves 2D disk clamp, no box-pyramid anisotropy).
- **S-7 (Two-body free collision momentum conservation):** Oblique elastic collision between two free rigid bodies in zero gravity conserves total linear momentum $mathbf{P}$ and angular momentum $mathbf{L}$ to machine-scaled tolerance ($< 10^{-5}$ `float32`, $< 10^{-12}$ `float64`).
- **S-8 (Far-from-origin `deltaPos`):** 5-box stack at $(50{,}000, 50{,}000, 50{,}000),	ext{m}$ in `float64` matches origin stack to $< 10^{-9},	ext{m}$.

---

## 6. Cartograph Search & Extraction Plan

- **Searched (2026-12-17):**
  - `.cartograph/departments/`: contains only `woodworking` (no physics/simulation department).
  - `.cartograph/library/`: `rg -i -l "solver|constraint|impulse|pgs|tgs|xpbd|lcp|physics|nim|integrat|matrix|linear|collision" .cartograph/library --glob "widget.json"` returned only `universal-quat3d-nim`, `universal-aabb3d-nim` (both extracted by us in Cycle 3), and `modeling-cutlist-nest-python`. No reusable constraint solver, ONB, or LCP/PGS/TGS Nim widgets exist yet.
- **Planned Extractions (when Layer 4 is built):**
  1. `universal-onb3d-nim`: Branchless Duff et al. (2017) orthonormal basis generator from unit 3D normal (pure `func`, generic `T: SomeFloat`, zero dependencies — useful across graphics, raytracing, and physics).
  2. `universal-soft-constraint-nim`: Ross Nordby / Catto mass-independent soft constraint coefficient calculator + 1D/2D disk-clamped impulse primitives.

---

## 7. Citations

1. Catto, E. (2005). *Iterative Dynamics with Temporal Coherence*. GDC 2005.
2. Catto, E. (2009). *Modeling and Solving Constraints*. GDC 2009.
3. Catto, E. (2011). *Soft Constraints: Reinventing the Spring*. GDC 2011.
4. Catto, E. (2024). *Solver2D* & Box2D v3.0 *Soft Step*. `https://box2d.org/posts/2024/02/solver2d/`.
5. Rouwe, J. *Jolt Physics Architecture*. `https://github.com/jrouwe/JoltPhysics/blob/master/Docs/Architecture.md`.
6. Macklin, M., Müller, M., & Chentanez, N. (2016). *XPBD: Position-Based Simulation of Compliant Constrained Dynamics*. ACM MIG 2016.
7. Müller, M., Macklin, M., Chentanez, N., Jeschke, S., & Kim, T.-Y. (2020). *Detailed Rigid Body Simulation with Extended Position Based Dynamics*. Computer Graphics Forum 39(8).
8. Duff, T., Burgess, J., Christensen, P., Hery, C., Kensler, A., Liani, M., & Villemin, R. (2017). *Building an Orthonormal Basis, Revisited*. JCGT 6(1), 1–8.
