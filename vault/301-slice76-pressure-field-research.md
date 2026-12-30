# Note 301 — Cycle 300 (Slot 0): Slice 76 research — pressure-field (hydroelastic) compliant contact

Track: **Build Slice 76, even, Creative Physics Exploration** (cycles 300–303, build at cycle 303).

## Why this topic
The engine has rigid TGS contact, DEM Hertz–Mindlin for granular particles, XPBD soft bodies and MPM, but **no compliant contact for nominally rigid bodies**. Checked on 2026-12-30: `grep -rli hydroelastic src` finds 0 files, and `world.nim` has no penalty/compliant/Hunt–Crossley rigid-contact path. Robotics and grasping, tactile sensing, padded grippers and smooth rocking or rolling all need contact patches with continuous wrenches. Point-contact manifolds cannot give these. It also grows naturally out of Slice 75: patch contact gives a continuous restoring moment on resting boxes, which is the root of the chatter class seen in OQ-S73-5.

## Sources (read this cycle)
- R. Elandt, E. Drumwright, M. Sherman, A. Ruina, *A pressure field model for fast, robust approximation of net contact force and moment between nominally rigid objects*, IROS 2019, arXiv:1904.11433. Pressure Field Contact (PFC) precomputes a continuous pressure field inside each object. The contact surface is where the two fields are equal. Static pressure is supplemented by rate-dependent dissipative pressure and friction, and the wrench is the integral of traction over that surface. Fields need not satisfy mechanical equilibrium. The method shows the right trends of force, moment and stiffness with load and gives continuous wrenches even for coarse meshes.
- J. Masterjohn, D. Guoy, J. Shepherd, A. Castro, *Velocity Level Approximation of Pressure Field Contact Patches*, arXiv:2110.04157. A discrete-in-time approximation of PFC for velocity-level time steppers, at real-time rates, implemented in Drake. **This is the form we need, since our solver is velocity-level TGS.**
- Drake, *Hydroelastic Contact User Guide* (drake.mit.edu/doxygen_cxx/group__hydroelastic__user__guide.html): parameters are the hydroelastic modulus (Pa, "seldom ≥ 1e8"), the resolution hint (circle edge count N = ⌈2πr/h⌉), Hunt–Crossley dissipation (s/m; the inverse is roughly the maximum bounce velocity, typical 10–50), and compliant vs rigid hydroelastic geometry. When one body is rigid, the contact surface lies on the rigid surface.
- Drake, *Margin for Hydroelastic Contact* (group__hydro__margin.html): fixed-step discrete schemes give intermittent-contact instability at large dt (two stacked boxes at 10 ms). Drake adds a geometric margin and speculative constraints. **Adopt this as a design input.**

## Analytic reference (derived here; check it at slot 1)
Compliant sphere, radius r, modulus E, linear field p(x) = E·(r − |x − c|)/r (zero on the surface, E at the centre), pressed by depth d into a rigid half-space. Let c₀ = r − d. The contact surface is the disk on the plane, of radius a = √(2rd − d²). With ρ = √(s² + c₀²):

  F(d) = 2πE ∫_{c₀}^{r} (1 − ρ/r) ρ dρ = 2πE [ (r² − c₀²)/2 − (r³ − c₀³)/(3r) ] = πE d² (1 − 2d/(3r)).

This gives F ∝ d² for small d, against Hertz's d^{3/2}. PFC claims trends, not Hertz exactness, so gates compare to **this PFC closed form**, while Hertz (`cg/universal_hertz_mindlin_contact_nim`) is reported as a trend reference only. Static rest depth: solve mg = F(d). The surface is a plane, so the moment about the disk centre is 0 by symmetry.

Two equal compliant spheres (same E and r): the equal-pressure surface is the bisecting plane. Each sphere penetrates d/2, so F = πE (d/2)² (1 − d/(3r)). For unequal moduli the surface shifts toward the softer body (OQ-S76-2).

## Draft scope for Slice 76 (finalised at slot 2)
- `src/nim_physics/collision/pressure_field.nim` (generic T). Analytic linear pressure fields for sphere, box and capsule, with no tet meshes in v1. Contact-surface polygons: compliant vs rigid half-space/box face by clipping on the rigid surface, and compliant vs compliant by intersecting at the equal-pressure surface. Quadrature returns force, centroid, moment and per-point (p, ∂p/∂n).
- A world integration in the spirit of Masterjohn 2022: per patch, convert quadrature points into compliant normal constraints with stiffness kᵢ = Aᵢ·∂p/∂n and Hunt–Crossley damping (1 + d·vₙ), solved implicitly inside TGS as soft constraints. Coulomb friction is regularised per quadrature point. Opt-in per body (`HydroMaterial`: modulus, dissipation, compliant/rigid). Rigid point contact stays the default.
- Margin and speculative contact, after Drake, to stop chatter at dt = 1/60.

## Draft test plan (S76-*, f64 and f32)
1. Quadrature vs closed form F(d): resolution sweep N ∈ {8, 16, 32, 64}, relative error falling with N; bound set at slot 1 from a prototype.
2. Static rest depth through `step()`: a sphere settles to d* with mg = F(d*). Sweep E ∈ {1e4..1e8} Pa × m ∈ {0.01, 1, 100} kg × dt ∈ {1/60, 1/240, 1/1000}.
3. Energy: an undamped drop returns rebound height ratio ≥ 1 − ε(dt). With dissipation, COR follows the Hunt–Crossley trend (monotone in impact speed).
4. Continuous moment: a box rocking on a plane, with torque continuous in tilt and no chatter at rest (FD rate as in `slice75_gates.fdRate`).
5. Two-compliant symmetry: equal spheres give a bisector surface and equal and opposite wrenches; linear momentum is conserved.
6. Friction: a block on an incline sticks below tanθ = μ and slides above it, against analytic acceleration.
7. Determinism serial = par(1) = par(4), ARC = ORC, 0 allocs/step bench `hydroelastic_stack`, example `examples/hydroelastic_grasp.nim`, snapshot round-trip.

## Cartograph search (this cycle)
Searched `.cartograph/library/universal` (Nim widgets): **no pressure-field or hydroelastic widget.**
- `universal-hertz-mindlin-contact-nim`: trend reference for gate 1, and possibly its tangential regularisation for friction. Check signatures at slot 1.
- `universal-contact-manifold3d-nim`: possible output container for patch points.
- `universal-gjk-epa3d-nim`, `universal-static-bvh3d-nim`: broadphase and narrowphase reuse.
- `universal-curve-validation-nim`: F(d) curve comparison in gate 1.
- **Extraction candidate:** analytic pressure fields and contact-surface quadrature, as `universal-pressure-field-contact3d-nim`.

## Open questions raised
- **OQ-S76-1:** box pressure field. Is it distance-to-boundary divided by the minimum half-extent (non-smooth at medial planes), or a smooth alternative? Confirm Drake's choice. Analytic F(d) for a face-down box.
- **OQ-S76-2:** closed form for unequal-modulus sphere pairs, plus sphere–box.
- **OQ-S76-3:** implicit stiffness in TGS: per-point soft constraints vs an aggregated 6×6 patch stiffness, stable at E = 1e8 Pa, dt = 1/60.
- **OQ-S76-4:** margin/speculative contact for a velocity-level fixed step, and its interaction with the existing speculative CCD.
