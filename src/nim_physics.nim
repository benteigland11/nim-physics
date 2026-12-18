## General-purpose 3D physics engine in Nim.
##
## Core modules are parameterized over `T: SomeFloat` so callers can choose
## `float32` for real-time games or `float64` for scientific simulations.

import nim_physics/math/[scalar, vec3, mat3, quat, transform, aabb, inertia]
import nim_physics/[determinism, integrators, rotation_dynamics]

export scalar, vec3, mat3, quat, transform, aabb, inertia
export determinism, integrators, rotation_dynamics
