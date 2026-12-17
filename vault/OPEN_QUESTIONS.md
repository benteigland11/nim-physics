# Open Research Questions

Prioritized queue for the initial 3:1 research-to-build cycles:

1. **Math & Orientation Conventions (Cycle 1 target):**
   - `Quat[T]` and `Mat3[T]` memory layout, Hamilton convention, normalization drift handling, and SIMD/value-type ergonomics in Nim 2.x.
2. **Time Integrators for Dual Workloads:**
   - How to expose a clean integrator interface that serves both real-time rigid bodies (Symplectic Euler / Velocity Verlet) and scientific computing (RK4, Yoshida 4th-order symplectic) with measurable convergence-order tests.
3. **Rigid Body State & Inertia Tensors:**
   - Body-frame vs. world-frame inverse inertia tensor storage, angular velocity integration (exponential map vs. quaternion derivative), and gyroscopic torque stability (Dzhanibekov effect test).
4. **Memory Layout (AoS vs. SoA) in Nim:**
   - Tradeoffs between ergonomic object-of-fields and cache-friendly SoA / handle-indexed arenas in Nim ARC/ORC.
5. **Broadphase & Narrowphase Collision Architecture:**
   - Dynamic AABB tree (BVH) vs. Sweep-and-Prune; analytic sphere/box/capsule pairs before general GJK/EPA + clipping manifolds.
6. **Constraint Solver Choice:**
   - Projected Gauss-Seidel / Sequential Impulses (Erin Catto / Box2D / Jolt style) vs. XPBD for unified rigid-body, joint, and soft-body extensibility.
