# Nim Physics Research Vault

Structured, citation-backed research notes, architectural decisions, and numerical verification plans for `nim-physics`.

## Core Docs
- `ARCHITECTURE.md` — layered engine architecture, conventions, and cross-cutting decisions
- `OPEN_QUESTIONS.md` — prioritized research queue for upcoming wakes
- `CYCLE_STATE.json` — current 3:1 loop counter (`slot = cycle mod 4`)

## Research Notes
- `001-math-and-nim-precision.md` — Cycle 0: generic 3D math conventions, precision tolerances, Nim ARC/ORC idioms, Build Slice 1 API & invariant test plan
- `002-integrators-and-rotational-dynamics.md` — Cycle 1: symplectic translational integrators (SE, Verlet, Yoshida4, RK4), Euler's rotational equations (Catto/Bullet implicit gyroscopic Euler vs McLachlan Lie–Poisson splitting), Build Slice 2 API & invariant test plan
- `003-collision-and-broadphase.md` — Cycle 2: Dynamic AABB Tree broadphase (SAH, fat AABBs, local rotations), GJK + EPA narrowphase, SAT/clipping 4-point contact manifolds with feature-ID warm-start cache, Build Slice 3 spec & Cartograph Nim authoring rules
- `004-slice1-build-results.md` — Cycle 3 (Build Slice 1): Layer 0 math implementation, calibrated f32/f64 invariant measurements under ARC/ORC, and Cartograph widget extractions (`universal-quat3d-nim`, `universal-aabb3d-nim`)
- `005-rigid-body-storage-and-memory-layout.md` — Cycle 4: generational 64-bit handles, Box2D-v3-style 3-tier hot/cold memory split, and empirical Nim 2.4.4 ARC benchmarks (Hot/Cold AoS vs Fat AoS vs full SoA)
- `006-constraint-solver-architecture.md` — Cycle 5: constraint solver comparison (PGS+Baumgarte, PGS+NGS, TGS_Soft / Soft Step, XPBD), Ross Nordby mass-independent soft constraints, speculative contacts vs CCD, and empirical Nim 2.4.4 ARC stacking/mass-ratio/energy benchmarks
- `007-determinism-and-slice2-preflight.md` — Cycle 6: four flavors of determinism (Box2D v3, Jolt, Rapier), empirical Nim 2.4.4 + GCC 14.2.0 `-ffp-contract=off` FMA verification, canonical FNV-1a float state hashing, and finalized Build Slice 2 pre-flight checklist for Cycle 7
- `008-slice2-build-results.md` — Cycle 7 (Build Slice 2): Layer 1 integrators, rotational dynamics, determinism (`config.nims` + `StateHasher`), verified invariants across f32/f64/ARC/ORC/Release, and 3 Cartograph widget extractions
- `009-islands-sleeping-and-graph-coloring.md` — Cycle 8: simulation islands (Union-Find vs Box2D v3 persistent islands), Jolt 3-point bounding-sphere sleeping, Box2D v3 24-color bitmask graph coloring, and empirical Nim 2.4.4 ARC wide-4 SIMD vs scalar benchmarks
- `010-soft-bodies-xpbd-and-fields.md` — Cycle 9: Layer 5 soft bodies (Small Steps XPBD, local-origin `deltaPos` precision, signed tet volume & Stable Neo-Hookean, dihedral bend/LRA, two-way rigid–soft coupling, conservative vs non-conservative force fields) with Nim 2.4.4 ARC empirical verification
- `011-collision-slice3-preflight.md` — Cycle 10: Build Slice 3 pre-flight (Catto 2025 greedy SAH Dynamic AABB Tree, empirical Nim 2.4.4 EPA `float64` polytope promotion & local-origin shift benchmark, finalized Layer 2 API & C-1..C-9 tolerances, Cartograph extraction plan)
- `012-slice3-build-results.md` — Cycle 11 (Build Slice 3): Layer 2 collision & broadphase (`shapes`, `broadphase`, `manifold`, `gjk_epa`, `analytic`), verified C-1..C-9 invariants across f32/f64/ARC/ORC/Release/`-march=native`, and 3 Cartograph widget extractions (`universal-dynamic-bvh3d-nim`, `universal-gjk-epa3d-nim`, `universal-contact-manifold3d-nim`)
- `013-contact-cache-friction-and-restitution.md` — Cycle 12: double-buffered sorted-merge persistent contact cache (6.71× faster than Table+sort, bitwise deterministic), Duff 2017 ONB equator-flip tangent re-projection, isotropic 2D Coulomb disk friction vs 1D box clamp, and `TGS_Soft` single-shot restitution calibration
- `014-raycast-sweep-ccd-and-core-joints.md` — Cycle 13: watertight Ize (2013) ray–AABB & ordered closest-first BVH raycast/sweep (2.27× fewer nodes), van den Bergen (2004) GJK-Raycast linear-cast CCD, and `TGS_Soft` Distance / 3×3 Ball-Socket / 5-DOF Hinge joints (limits & motors)
- `015-dynamics-slice4-preflight.md` — Build Slice 4 Pre-Flight (Cycle 14): empirical end-to-end 3D `TGS_Soft` prototype (`vault/prototypes/slice4_preflight_sim.nim`), 4 critical integration traps caught & fixed, finalized `collision/queries.nim` + `dynamics/*.nim` API spec, calibrated `DYN-1..DYN-10` / `Q-1..Q-3` / `J-1..J-3` tolerances, and Cartograph widget plan.
- `016-slice4-build-results.md` — Cycle 15 (Build Slice 4): Layer 2 queries/CCD (`queries.nim`), Layer 3 rigid-body dynamics (`arena`, `islands`, `graph_color`, `sleeping`, `contact_cache`, `solver`, `joints`, `world`), verified DYN-1..DYN-10 / Q-1..Q-3 / J-1..J-3 across f32/f64/ARC/ORC/Release/`-march=native`, and 4 Cartograph widget extractions (`universal-gen-arena-nim`, `universal-union-find-nim`, `universal-graph-coloring-nim`, `universal-onb3d-nim`)
- `017-soft-mesh-topology-neohookean-bending.md` — Cycle 16: Layer 5 mesh foundation for Build Slice 5 — box tet topology (5-tet Kuhn / 6-tet), Stable Neo-Hookean rest stability (`γ = 1 + μ/λ` mandatory), inversion recovery, low-ν lateral collapse on frictionless floors, dihedral vs isometric XPBD bending, vertex-disjoint coloring; Nim 2.4.4 f32/f64 prototype
