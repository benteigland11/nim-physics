# Open Research Questions

Prioritized queue mapped onto the hourly 3:1 loop (\`slot = cycle mod 4\`; slots 0–2 research, slot 3 build).

## Done: Cycle 1 (Slot 1) — Symplectic integrators & rotational kinematics

Answered in \`002-integrators-and-rotational-dynamics.md\`; Build Slice 2 spec ready.

## Next: Cycle 2 (Slot 2) — Collision & broadphase architecture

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

## Discovered in Cycle 1

- Build order: Slice 2 (integrators, rotation dynamics) depends on Slice 1 \`Quat\`/\`Mat3\`; cycle 3 builds Slice 1, cycle 7 should build Slice 2 unless collision (note 003) is judged more urgent.
- Yoshida4 takes negative substeps: define how it may interact with force fields that have state (springs with damping, contacts) — likely forbid outside conservative fields.
- Does \`gmImplicitEuler\` with 2–3 Newton iterations materially reduce the |L| loss seen with 1 iteration (0.727 after 100 s)? Measure in Slice 2.
- Splitting mode with external torques and contacts: Strang half-kicks around the free flow — confirm order 2 and interaction with the velocity-level constraint solver.
- Buss 2000 higher-order rotation integrators: worth comparing against splitting for scientific mode later.
