## Nim Physics — general-purpose 3D physics engine in Nim.
##
## Layer 0 (math) provides generic `T: SomeFloat` 3D primitives (`float32` & `float64`).
## Layer 1 (dynamics) provides symplectic translational integrators, rotational
## dynamics (implicit gyroscopic Euler & Lie-Poisson splitting), and deterministic hashing.
## Layer 2 (collision) provides Dynamic AABB Tree broadphase, convex shapes,
## GJK + float64-promoted EPA narrowphase, analytic fast-paths, and 4-point manifolds.

import ./nim_physics/math/[scalar, vec3, mat3, quat, transform, aabb, inertia]
import ./nim_physics/[integrators, rotation_dynamics, determinism]
import ./nim_physics/collision/[shapes, broadphase, manifold, gjk_epa, analytic]

export scalar, vec3, mat3, quat, transform, aabb, inertia
export integrators, rotation_dynamics, determinism
export shapes, broadphase, manifold, gjk_epa, analytic
