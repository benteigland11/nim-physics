# Architecture Blueprint

*Status: Day 0 Bootstrap (2026-12-17)*

## Core Principles

1. **3D from day 1:** All math, kinematics, collision shapes, and inertia tensors are 3D-native (right-handed coordinate system).
2. **Generic scalar precision (`T: SomeFloat`):**
   - `float32` for real-time games, interactive simulations, and high-throughput workloads.
   - `float64` for orbital/scientific computing, stiff systems, and high-accuracy validation.
3. **Layered modularity:**
   - **Layer 0 — Math:** `Vec3[T]`, `Quat[T]`, `Mat3[T]`, `Transform[T]`, `Aabb[T]`, inertia tensors.
   - **Layer 1 — Time Integration:** Symplectic Euler, Velocity Verlet, RK4, higher-order symplectic integrators (e.g. Yoshida) for scientific accuracy.
   - **Layer 2 — Collision Detection:** Broadphase (dynamic BVH / sweep-and-prune) + narrowphase (analytic primitives, GJK/EPA, SAT, persistent contact manifolds).
   - **Layer 3 — Constraint & Contact Solvers:** Sequential Impulse / PGS / TGS and/or XPBD, joints, friction, restitution, warm-starting, sleeping.
   - **Layer 4 — World & Benchmarks:** Simulation stepping, deterministic replays, energy/momentum conservation probes, and performance benchmarks.
4. **Invariant-first testing:** Every build slice ships with unit tests and quantitative physical invariants (conservation laws, symmetry, convergence order, or stability bounds).

## Current Implemented Surface

- `src/nim_physics/vec3.nim`: Generic `Vec3[T: SomeFloat]` with arithmetic, dot/cross products, length, normalization, and `approxEq`.
- `tests/test_smoke.nim`: `float32` and `float64` smoke tests and vector invariants.
