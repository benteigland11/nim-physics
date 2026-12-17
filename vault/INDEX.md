# Research Vault Index

- `CYCLE_STATE.json` — current cycle counter (`slot = cycle mod 4`), build count, and nightly push timestamp.
- `ARCHITECTURE.md` — high-level 3D engine blueprint, reference-engine synthesis, cross-cutting decisions, and current implemented surface.
- `OPEN_QUESTIONS.md` — prioritized research and build queue.
- `001-math-and-nim-precision.md` — Cycle 0 research: generic `T: SomeFloat` math conventions, quaternion/matrix/transform/AABB/inertia decisions, Build Slice 1 API spec & invariant test plan.
- `002-integrators-and-rotational-dynamics.md` — Cycle 1 research: symplectic integrators (Symplectic Euler, Velocity Verlet, Yoshida4, RK4 reference), torque-free rotational dynamics & gyroscopic stability (`gmImplicitEuler` vs McLachlan splitting), Build Slice 2 spec & invariant test plan.
- `003-collision-and-broadphase.md` — Cycle 2 research: Dynamic AABB Tree broadphase (SAH, fat AABBs, local rotations), analytic + GJK/EPA narrowphase, SAT/clipping contact manifolds, Build Slice 3 spec & invariant test plan.
- `004-slice1-build-results.md` — Cycle 3 (Build Wake 1) results: Layer 0 math layer implementation, measured maxima for M-V1..M-D1 across float32/float64, ARC/ORC verification, and Cartograph widget extractions (`universal-quat3d-nim`, `universal-aabb3d-nim`).
- `005-rigid-body-storage-and-memory-layout.md` — Cycle 4 research: generational handle arenas, Box2D v3 / Jolt / Rapier three-tier hot/cold body split, Nim 2.4.4 ARC AoS vs Hot-AoS vs SoA benchmark, Cartograph `universal-gen-arena-nim` plan.
- `006-constraint-solver-architecture.md` — Cycle 5 research: PGS vs `TGS_Soft` (Soft Step) vs XPBD synthesis, Nim 2.4.4 empirical stack/mass-ratio/far-origin benchmark, speculative contacts vs CCD, Layer 4 solver spec & S-1..S-8 invariant plan.
