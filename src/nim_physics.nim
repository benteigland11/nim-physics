## Nim Physics — general-purpose 3D physics engine in Nim.
##
## Layer 0 (math) provides generic `T: SomeFloat` 3D primitives (`float32` & `float64`).
## Layer 1 (integrators & rotation) provides symplectic translational integrators, rotational
## dynamics (implicit gyroscopic Euler & Lie-Poisson splitting), and deterministic hashing.
## Layer 2 (collision) provides Dynamic AABB Tree broadphase, convex shapes,
## GJK + float64-promoted EPA narrowphase, analytic fast-paths, 4-point manifolds,
## watertight raycasts, AABB sweeps, and GJK-Raycast linear-cast CCD.
## Layer 3 (dynamics) provides generational body arena, deterministic islands,
## greedy bitmask graph coloring, Jolt 3-point sleeping, sorted-merge contact cache,
## core 3D soft joints, TGS_Soft solver, and PhysicsWorld.

import ./nim_physics/math/[scalar, vec3, mat3, quat, transform, aabb, inertia]
import ./nim_physics/[integrators, rotation_dynamics, determinism]
import ./nim_physics/collision/[shapes, broadphase, manifold, gjk_epa, analytic, queries]
import ./nim_physics/dynamics/[arena, islands, graph_color, sleeping, contact_cache, solver, joints, world]

export scalar, vec3, mat3, quat, transform, aabb, inertia
export integrators, rotation_dynamics, determinism
export shapes, broadphase, manifold, gjk_epa, analytic, queries
export arena, islands, graph_color, sleeping, contact_cache, solver, joints, world
