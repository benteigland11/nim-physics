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
## Layer 5 (soft & fields) provides XPBD soft bodies (Coupled 2x2 Stable Neo-Hookean tets,
## singularity-free signed-atan2 dihedral & isometric cloth bending, SpatialHash3D self-collision,
## two-way rigid-soft coupling) and compile-time split conservative/dissipative 3D force fields.
## Layer 6 (fluid) provides generic 3D XPBD-PBF particle fluids (Wendland C2 / Cubic Spline /
## Poly6+Spiky kernels, Akinci boundary samplers & Psi_b, thread-safe 2-pass parallel CSR
## neighbor search, Jacobi & Gauss-Seidel solvers, XSPH + vorticity confinement, and
## deterministic two-way rigid-body coupling).

import ./nim_physics/math/[scalar, vec3, mat3, quat, transform, aabb, inertia, morton3d]
import ./nim_physics/[integrators, rotation_dynamics, determinism, numerical_validation]
import ./nim_physics/collision/[shapes, broadphase, manifold, gjk_epa, analytic, queries, static_bvh, heightfield, tri_narrowphase, compound, compound_narrowphase, rotational_ccd]
import ./nim_physics/dynamics/[arena, islands, graph_color, sleeping, contact_cache, solver, joints, spatial, articulation, vehicle, tendon, world, snapshot]
import ./nim_physics/soft/[mesh, spatial_hash, constraints, soft_body, xpbd, coupling, cosserat_rod, mls_mpm]
import ./nim_physics/fields/[fields, electromagnetics, aerodynamics, orbital, marine, mooring, propulsion]
import ./nim_physics/parallel/[pool, hypergraph_color]
import ./nim_physics/fluid/[kernels, boundary, rheology, view_factors, acoustic_probes, reverb_enclosure, vibro_panel, pbf_solver, fluid_coupling, fluid_multiphysics, multiphysics_world, eulerian_grid, eulerian_free_surface_types]

export scalar, vec3, mat3, quat, transform, aabb, inertia, morton3d
export integrators, rotation_dynamics, determinism, numerical_validation
export shapes, broadphase, manifold, gjk_epa, analytic, queries, static_bvh, heightfield, tri_narrowphase, compound, compound_narrowphase, rotational_ccd
export arena, islands, graph_color, sleeping, contact_cache, solver, joints, spatial, articulation, vehicle, world, snapshot
export mesh, spatial_hash, constraints, soft_body, xpbd, coupling, cosserat_rod, mls_mpm
export fields, electromagnetics, aerodynamics, orbital, marine, mooring, propulsion
export pool, hypergraph_color
export kernels, boundary, rheology, view_factors, acoustic_probes, reverb_enclosure, vibro_panel, pbf_solver, fluid_coupling, fluid_multiphysics, multiphysics_world, eulerian_grid, eulerian_free_surface_types
import ./nim_physics/validation
export validation
import ./nim_physics/fracture/brittle_fracture
import ./nim_physics/granular/dem
export brittle_fracture
import ./nim_physics/collision/pressure_field
import ./nim_physics/dynamics/hydroelastic
export pressure_field, hydroelastic
import ./nim_physics/dynamics/thermal
export thermal
export dem
import ./nim_physics/dynamics/drivetrain
export drivetrain

import ./nim_physics/flex/[beam_fe3d, sym_eigen, flex_body]
export beam_fe3d, sym_eigen, flex_body

import ./nim_physics/flight/[flight_types, aero_tables, atmosphere, aircraft, f16_data, trim, controller, flight_state]
export flight_types, aero_tables, atmosphere, aircraft, f16_data, trim, controller, flight_state
