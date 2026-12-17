# Open Research Questions

Prioritized queue mapped onto the hourly 3:1 loop (\`slot = cycle mod 4\`; slots 0–2 research, slot 3 build).

## Next: Cycle 1 (Slot 1) — Symplectic integrators & rotational kinematics

1. Compare **semi-implicit (symplectic) Euler**, **Störmer/Velocity Verlet**, **RK4**, and **Yoshida 4th-order** composition for separable Hamiltonian systems (Hairer–Lubich–Wanner 2006; Yoshida 1990). Specify convergence-order tests (halve dt, check error ratio ≈ 2, 4, 16, 16) on the harmonic oscillator and Kepler orbit, plus bounded energy-drift tests over 10^5–10^6 steps.
2. Rotational dynamics of a torque-free rigid body: Euler's equations \`I ω̇ + ω × (I ω) = 0\`. Design conservation tests: angular momentum in world frame \`|L|\`, kinetic energy \`½ ω·L\`, and the **Dzhanibekov / tennis-racket** flip about the intermediate principal axis (periodicity and boundedness).
3. Orientation update: first-order quaternion derivative + renormalization vs exponential map (Rodrigues) vs higher-order Lie-group updates; world-frame vs body-frame angular velocity storage (MuJoCo stores free-joint angular velocity in the body frame).
4. Output: note \`002-integrators-and-rotational-dynamics.md\` with integrator interface spec and test plan for Build Slice 2.

## Then: Cycle 2 (Slot 2) — Collision & broadphase architecture

1. **Dynamic AABB tree** (Catto, "Dynamic BVH"; binary tree with surface-area heuristic and rotations) vs **Sweep-and-Prune** (Bullet \`btAxisSweep3\`-style) vs Jolt's quad tree: update cost under coherent motion, query cost, determinism, memory.
2. **GJK** robustness in f32 vs f64 (van den Bergen 2003): termination tolerances, degenerate simplices, origin-inside handling; **EPA** for penetration depth and its failure modes; fallback analytic tests for sphere/box/capsule pairs.
3. Contact manifold generation: SAT + face clipping (Jolt \`ManifoldBetweenTwoFaces\`), manifold reduction to ≤4 points, persistent contact caching for warm starting.
4. Output: note \`003-collision-and-broadphase.md\` with broadphase choice and narrowphase test plan.

## Then: Cycle 3 (Slot 3) — Build Slice 1

Implement the math layer per \`001-math-and-nim-precision.md\` §9 and verify §10 invariants with \`nimble test\`.

## Backlog (later cycles)

5. **Rigid body storage & memory layout:** generational handle arenas (Rapier model), AoS vs SoA in Nim ARC/ORC, SIMD opportunities.
6. **Constraint solver:** Sequential Impulses / PGS with warm starting (Catto GDC 2009; Jolt) vs TGS vs XPBD (Macklin et al. 2016) for unified rigid/joint/soft bodies.
7. **Determinism:** ordering rules, platform/compiler floating-point flags, replay tests (Jolt requires identical API call order).
8. **Soft bodies / fields layer.**

## Discovered in Cycle 0

- Existing \`Vec3.normalize\` overflows/underflows for extreme magnitudes and hides degenerate zero input — address in Slice 1 (note 001 §2.1).
- \`epsilon\` lives in \`std/fenv\`, not \`std/math\`, in Nim 2.4.4.
- Quaternion component order differs between engines (Jolt/Bullet/glam/glTF vector-first vs MuJoCo scalar-first) — relevant for any future MJCF import.
