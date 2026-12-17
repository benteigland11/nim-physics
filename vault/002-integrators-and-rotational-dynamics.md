# 002 — Integrators and Rotational Dynamics

*Cycle 1 · Slot 1 (research) · 2026-12-17.* Answers OPEN_QUESTIONS "Cycle 1" items 1–4 and fixes the integrator API + numerical test plan for **Build Slice 2** (which follows Slice 1, the math layer of note 001).

## 1. Scope and question

Which time integrators should the core ship, how should rigid-body rotation (Euler's equations with the gyroscopic term) be advanced, and which numerical invariants prove each one correct in both `float32` and `float64`?

## 2. Translational integrators (separable `H = T(p) + V(q)`)

| Method | Order | Force evals / step | Symplectic | Time-reversible | Role in nim-physics |
|---|---|---|---|---|---|
| Semi-implicit (symplectic) Euler | 1 | 1 | yes | no | **Default for rigid bodies** (matches Jolt/Box2D/Bullet velocity-then-position update; constraint solvers operate on velocities) |
| Störmer–Verlet / leapfrog (kick-drift-kick) | 2 | 1 (FSAL) | yes | yes | Particles, N-body, molecular / orbital scientific use |
| Yoshida 4 (triple-jump composition of Verlet) | 4 | 3 | yes | yes | High-accuracy conservative scientific runs |
| Classical RK4 | 4 | 4 | no | no | **Accuracy reference only** in tests; secular energy drift over long runs |

Facts used:
- Leapfrog in kick-drift-kick form: `v½ = v + ½ a(x) h; x' = x + v½ h; v' = v½ + ½ a(x') h`; it is time-reversible and symplectic, so it conserves a slightly modified energy; variable step sizes destroy that property (Wikipedia "Leapfrog integration", citing Skeel 1993, BIT 33:172–175).
- Yoshida 4th order (Yoshida 1990, *Phys. Lett. A* 150:262–268, eq. 4.6): `w1 = 1/(2 − 2^{1/3})`, `w0 = −2^{1/3}/(2 − 2^{1/3})`, drift coefficients `c1 = c4 = w1/2`, `c2 = c3 = (w0 + w1)/2`, kick coefficients `d1 = d3 = w1`, `d2 = w0`. Computed values (prototype, §5): `w1 = 1.3512071919596578`, `w0 = −1.7024143839193153`, `c1 = 0.6756035959798289`, `c2 = −0.17560359597982877` (matches Wikipedia's 0.6756 / −0.1756). Note the negative substeps: it steps backward in time, which matters for collision/contact code — **Yoshida must never be used inside the contact pipeline**, only for smooth force fields.
- Backward error analysis (Hairer, Lubich & Wanner, *Geometric Numerical Integration*, 2nd ed., Springer 2006, ch. IX): a symplectic method of order p applied with constant step exactly follows a modified Hamiltonian `H̃ = H + O(h^p)`, so energy error stays bounded and oscillatory over exponentially long times rather than drifting. Non-symplectic RK4 shows a secular drift.
- Worked exact invariant (verified in prototype §5): for `x'' = −ω²x` with symplectic Euler (`v ← v − hω²x; x ← x + hv`) the quadratic `Q = v² + ω²x² − hω² x v` is conserved **exactly**; measured max |ΔQ| = 7.9e-14 over 1e5 steps (f64, ω=1.3, h=0.05). This gives a sharp, analytic test instead of a hand-tuned tolerance.

## 3. Rotational dynamics

Euler's equations (body principal frame): `I ω̇ + ω × (I ω) = τ` (Wikipedia "Tennis racket theorem"; Catto, "Physics for Game Programmers: Numerical Methods", GDC 2015, slides 61–76). With `I1 < I2 < I3` torque-free spin about axes 1 and 3 is stable and about axis 2 is unstable (Dzhanibekov flip).

Options studied:
1. **Drop the gyroscopic term** (many game engines; Catto 2015 slides 66–70): stable but wrong — a spinning capsule "spins forever"; Catto saw visibly wrong behaviour in Diablo 3.
2. **Explicit / semi-implicit Euler with the gyroscopic term**: unstable, because the term is quadratic in ω and explicit extrapolation diverges (Catto 2015 slide 65).
3. **Implicit Euler on the gyroscopic term, body frame, one Newton step** (Catto 2015 slides 71–76; Bullet `btRigidBody::computeGyroscopicImpulseImplicit_Body`): solve `I_b(ω₂ − ω₁) + h ω₂ × I_b ω₂ = 0` with Jacobian `J = I_b + h(skew(ω_b) I_b − skew(I_b ω_b))`, apply explicit torques by superposition. Working in body coordinates keeps `I_b` constant. Bullet also has a world-frame variant (`computeGyroscopicImpulseImplicit_World`).
   - Property (derived here): from `L₂ = L₁ − h ω₂ × L₂`, dotting with `L₂` gives `|L₂|² = L₁·L₂ ≤ |L₁||L₂|`, so the exact implicit solution is **|L|-non-increasing** (dissipative, never blows up). Prototype with one Newton step confirmed 0 increases in 6000 steps.
   - Cost: it is dissipative. Prototype (I = (1,2,3), ω₀ = (0.01, 3, 0.01), h = 1/60, 100 s): |L| fell to **0.727** of its initial value while still flipping 13 times. Acceptable for games, unacceptable for scientific runs.
4. **Lie–Poisson splitting of the free rigid body** (McLachlan 1993, *Phys. Rev. Lett.* 71:3043, DOI 10.1103/PhysRevLett.71.3043; Dullweber, Leimkuhler & McLachlan 1997, *J. Chem. Phys.* 107(15):5840): split `H = Σ Lᵢ²/(2Iᵢ)`; each piece is an exact rotation of body-frame `L` about axis i by angle `h Lᵢ/Iᵢ`. Symmetric composition 1(h/2) 2(h/2) 3(h) 2(h/2) 1(h/2) is second-order, symplectic, time-reversible, and conserves |L| to rounding. Prototype, same case: max relative |L| error **7.0e-15**, max relative energy error **1.7e-5**, 13 flips. Orientation is updated with the same sub-rotations (body-frame quaternion right-multiplications), so attitude and momentum stay consistent.

**Decision.**
- Rigid bodies keep **world-frame ω** in storage (note 001 §5 stands); the gyroscopic step converts to body frame internally, exactly as Bullet/Catto do.
- `GyroMode` enum per world: `gmNone` (legacy/fast), `gmImplicitEuler` (**default for games**, Catto/Bullet), `gmSplitting` (**default for scientific `float64` worlds**; torque-free part via Lie–Poisson splitting, external torque applied as half-kicks around it, Strang style).
- Orientation update for game mode: exponential map from note 001 §5 (`integrateWorldOmega`).

## 4. Proposed Build Slice 2 API (`src/nim_physics/integrators.nim`, `src/nim_physics/rotation_dynamics.nim`)

```nim
type
  ParticleState*[T: SomeFloat] = object
    x*, v*: Vec3[T]
  AccelFn*[T] = proc (x: Vec3[T]): Vec3[T] {.closure.}   # separable forces only

proc stepSymplecticEuler*[T](s: var ParticleState[T]; a: AccelFn[T]; h: T)
proc stepVerlet*[T](s: var ParticleState[T]; a: AccelFn[T]; h: T)      # kick-drift-kick
proc stepYoshida4*[T](s: var ParticleState[T]; a: AccelFn[T]; h: T)
proc stepRK4*[T](s: var ParticleState[T]; a: AccelFn[T]; h: T)        # reference

# rotation_dynamics.nim — body principal frame, diagonal inertia
proc gyroImplicitEulerBody*[T](wBody: Vec3[T]; iBody: Vec3[T]; h: T): Vec3[T]   # 1 Newton step
proc freeRigidSplitStep*[T](q: var Quat[T]; lBody: var Vec3[T]; iBody: Vec3[T]; h: T)
proc eulerRhsBody*[T](wBody, iBody, torqueBody: Vec3[T]): Vec3[T]                # for RK4 reference
```
Constants: Yoshida coefficients computed as `T` via `pow(2.0, 1/3)` at compile time (`const`) and converted, so f32 gets correctly rounded values. Dependencies: `Vec3`, `Quat`, `Mat3` from Slice 1 (Slice 2 is blocked on Slice 1).

## 5. Numerical invariant test plan (Slice 2) — run for `float64`, and for `float32` with tolerances scaled by `epsilon(T)`

| ID | Test | Pass criterion |
|---|---|---|
| I-1 | Convergence order, harmonic oscillator ω=1, t=0→10, h ∈ {0.1, 0.05, 0.025} | error ratio per halving ≈ 2 (SE), 4 (Verlet), 16 (Yoshida4, RK4); accept ±15% (f64 only; f32 rounding floors RK4/Y4) |
| I-2 | Symplectic Euler exact modified invariant `Q` (§2) over 1e5 steps | |ΔQ|/Q ≤ 1e3·eps(T)·√steps-style bound; f64 prototype gave 7.9e-14 abs |
| I-3 | Long-run energy, Kepler orbit e=0.5, 1e5 steps | Verlet & Yoshida: |ΔE| bounded, no linear trend (fit slope of max-per-window ≈ 0); RK4 shows monotone drift — assert it does, to prove the test can detect drift (planted control) |
| I-4 | Time reversibility | Verlet / Yoshida: N steps forward, negate v, N steps → initial state within 1e2·eps·N |
| I-5 | Angular momentum of central-force orbit | `x × v` conserved by Verlet to rounding |
| R-1 | Euler RHS sign | finite-difference check of split flows vs `L × ω` (prototype: matches to 1e-6 with t=1e-6) |
| R-2 | Splitting conserves |L| | intermediate-axis case of §3: rel |L| error ≤ 1e2·eps(T)·√steps; energy rel error bounded (≤1e-4 f64 at h=1/60) |
| R-3 | Implicit gyro is |L|-non-increasing | never increases over 6000 steps; and |L| must decrease measurably for the intermediate-axis case (detects accidental no-op) |
| R-4 | Axisymmetric top analytic solution (I1=I2) | ω3 constant; (ω1,ω2) rotate at Ω = (I3−I1)/I1·ω3; compare splitting to closed form, error O(h²) (ratio ≈4 on halving) |
| R-5 | Dzhanibekov flip | both gyro modes produce periodic sign flips of ω2 for intermediate axis, none for axes 1 and 3 with the same perturbation |
| R-6 | World-frame L conservation with orientation | `R(q)·L_body` constant in world (splitting mode) to rounding; quaternion norm within 1e2·eps |
| R-7 | Determinism | identical bitwise results on two runs of each test |

## 6. Cartograph search (this wake)

- `.cartograph/` linked with `cartograph link`. Local library contents: 5 widgets, all `modeling` (SendCutSend DFM, rounded-rect clearance, router jig, cut-list nesting, lumber sizing). Department: `woodworking` only.
- Searched `widget.json` for integrator / ODE / quaternion / rigid / Euler / Verlet: **no matches**. Nothing to reuse for Slice 1 or 2.
- Cartograph supports `--language nim` with `--domain gamedev` or `universal`. **Extraction candidates** once built and tested: `universal-symplectic-integrators-nim` (SE / Verlet / Yoshida4 / RK4 over a generic state) and `gamedev-gyroscopic-implicit-nim` (one-Newton-step implicit gyroscopic solve). Both are self-contained and portable. Extract during the Slice 2 build wake after `nimble test` passes.

## 7. Reproducibility

All numbers in §2–§3 come from `vault/prototypes/002_rotation_proto.py` (Python + numpy, f64), run this wake. They are prototype measurements, not engine results; Slice 2 must reproduce them in Nim.

## 8. References

- H. Yoshida, "Construction of higher order symplectic integrators", *Phys. Lett. A* 150 (1990) 262–268.
- E. Hairer, C. Lubich, G. Wanner, *Geometric Numerical Integration*, 2nd ed., Springer, 2006.
- R. D. Skeel, "Variable step size destabilizes the Störmer/leapfrog/Verlet method", *BIT* 33 (1993) 172–175.
- R. I. McLachlan, "Explicit Lie–Poisson integration and the Euler equations", *Phys. Rev. Lett.* 71 (1993) 3043. DOI 10.1103/PhysRevLett.71.3043.
- A. Dullweber, B. Leimkuhler, R. McLachlan, "Symplectic splitting methods for rigid body molecular dynamics", *J. Chem. Phys.* 107(15) (1997) 5840.
- S. R. Buss, "Accurate and efficient simulation of rigid-body rotations", *J. Comput. Phys.* 164(2) (2000) 377–406 (higher-order alternative; not adopted yet).
- E. Catto, "Physics for Game Programmers: Numerical Methods", GDC 2015 — https://box2d.org/files/ErinCatto_NumericalMethods_GDC2015.pdf
- Bullet3 `btRigidBody.cpp` — https://github.com/bulletphysics/bullet3/blob/master/src/BulletDynamics/Dynamics/btRigidBody.cpp
- Wikipedia, "Leapfrog integration"; "Tennis racket theorem" (accessed 2026-12-17).
