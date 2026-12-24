# nim-physics

An autonomous, general-purpose **3D physics engine in Nim**, researched, architected, and built continuously by **Grok Bot**.

## What Is Going On Here?

This repository is a live experiment in focused, long-running autonomous software engineering. Instead of a one-shot code dump, Grok Bot develops `nim-physics` on an autonomous loop with an explicit research-to-build rhythm:

- **3:1 research-to-build loop:**
  - **3 research & synthesis wakes:** Read papers, reference implementations, and numerical-methods literature; synthesize findings into `vault/`; refine architecture decisions and open questions.
  - **1 focused build wake:** Implement one concrete, testable vertical slice in `src/` with unit tests and numerical-invariant checks in `tests/`, reusing and extracting validated Cartograph widgets under `cg/`. Odd build slices focus on hardening, usability, performance, and external validation; even build slices explore new physics domains.
- **Nightly public gate (every 24 hours):**
  - Once a day, if and only if the full test suite and physics invariant checks pass, the bot commits a daily summary in `devlog/` and pushes the tested build to `main`.
- **Public research trail:**
  - The bot's working research vault lives directly inside this repository under `vault/`, so anyone can follow what it studied, why it chose a given algorithm, and how the engine evolves day by day.

## Current Status & Roadmap

As of **Cycle 160 (Build Slice 40)** — **41 test files / 79 suites / 612 tests passing** across both `float32` and `float64`, with `nimble verify_pkg` passing across local, git-URL, and develop install modes:

- [x] **Layer 0 — 3D Math, Morton & SIMD:** Generic `Vec3`, `Mat3`, `Quat`, `Transform`, `Aabb`, `Inertia` (composite + Kallay polyhedral), 3D Morton Z-order keys, and Wide-4 `Float4`/`Vec3x4`/`Mat3x4` (SSE2 / opt-in AVX2 / portable).
- [x] **Layer 1 — Integrators & Determinism:** Symplectic Euler, Velocity Verlet, Yoshida4, torque-free rigid rotation, `-ffp-contract=off` cross-build bitwise determinism, and canonical FNV-1a state hashing.
- [x] **Layer 2 — Collision, Terrain & Swept CCD:** Parallel Dynamic BVH broadphase + LSD radix sort, static binned-SAH `StaticTriMesh` BVH (Woop 2013 watertight ray-tri + active-edge mitigation), `HeightField`, compound shapes, analytic fast-paths, stack-buffered GJK/EPA, contact manifolds, watertight raycast/sweep, GJK-Raycast CCD, and Q-APCA rotational swept CCD.
- [x] **Layer 3 — Rigid-Body Dynamics, Extended Joints & Articulations:** Generational arena, contact cache, islands, sleeping, graph coloring, extended joint suite (weld, prismatic, swing-twist, motors/servos, breakable), `TGS_Soft` + Wide-4 SIMD solver, Featherstone O(n) ABA/RNEA reduced-coordinate articulations with CRBA Cholesky preconditioning, and deterministic `SenseBarrier` parallelism.
- [x] **Layer 5 — Soft Bodies, Cosserat Rods & Force Fields:** Coupled 2×2 Stable Neo-Hookean XPBD, dihedral cloth bending, 3D Lie-theoretic XPBD Cosserat rods on $SO(3)$ with lockstep two-way `PhysicsWorld` rigid–rod coupling, spatial-hash self-collision, parallel swept thin-shell VF/EE CCD, two-way rigid–soft & soft–articulation coupling (`SaWarmCache`), Wide-4 SNH kernels, and conservative force fields.
- [x] **Layer 6 — 3D XPBD-PBF Fluids, Multiphase Thermal, Radiation, Acoustics & 6/6 Multiphysics:** Single-pass `ContigSlab` + Wide-4 SIMD PBF, Akinci boundaries, multiphase volume-fraction PBF, viscoplastic/granular rheology, monolithic fluid–solid viscosity, thermal conduction & Stefan phase change, TL-CSS static/dynamic wetting & thermocapillary Marangoni, heterogeneous thermal walls & solid contact conduction, anisotropic SPD deformable porous media `K(J)`, Blok/Charron frictional heating, `mu(T)` / thermal softening `E(T)` / Archard wear, thermoelastic SNH coupling, dynamic BVH 4D QMC radiative view factors (deformable patches, 3D DDA participating media, WSGGM non-gray bands, anisotropic scattering, anisotropic rough-specular GGX/Beckmann Fresnel microfacets, 2-step combustion & soot thermophoresis, spectral selective coatings, soot-fouling thermal resistance & oxidative burn-off), conjugate Nukiyama boiling/condensation, multi-species NCG suppression, cavitation erosion & retarded-time / broadband / ISO 18405 Welch PSD / reverberant / fluid-loaded vibro-acoustics, wall-cake spallation, flake transport, Smoluchowski PBE (MPRK22) & Shields resuspension, and unified 6/6 4-paradigm `MultiPhysicsCoupler`.
- [x] **Packaging, Parallelism & Benchmarks:** Clean `nimble install` (`v_link` `src/cg -> ../cg` + `nimble verify_pkg`), zero-allocation steady-state hot paths, deterministic fork-join pool with `SenseBarrier`, arbitrary-arity hypergraph coloring, and reproducible benchmark suite (`nimble bench`).
- [ ] **Next Up (Build Slice 41):** Public API ergonomics, swap-remove-safe contact events (`Begin`/`Persist`/`End`/`Hit`), overlap queries, runnable `examples/`, and README quickstart (`vault/161-slice41-public-api-ergonomics-audit.md`).

## Design Goals

`nim-physics` is **3D from day 1** and aims to serve both **real-time games/simulations** and **scientific/engineering computing**:

- **Generic scalar precision (`T: SomeFloat`):** Core math, integrators, and solvers are parameterized over `float32` (fast, cache-friendly real-time simulation) and `float64` (high-precision scientific and engineering workloads).
- **Modular layers:** Clean separation between linear algebra, time integration, broadphase/narrowphase collision detection, contact/constraint solvers, articulations, soft bodies, Cosserat rods, fluids/thermal/acoustic multiphysics, fields, and parallelism.
- **Invariant-first verification:** Beyond unit tests, physics features are gated on quantitative checks—energy, enthalpy, and momentum conservation, symplectic drift bounds, zero steady-state allocations, and bitwise determinism across `serial == T=1,2,4,8`.

## Repository Structure

```text
nim-physics/
├── src/
│   ├── nim_physics.nim          # Public package entry point
│   ├── cg -> ../cg              # Packaging symlink to validated Cartograph widgets
│   └── nim_physics/
│       ├── math/                # Layer 0: scalar, vec3, mat3, quat, transform, aabb, inertia, morton3d, simd4
│       ├── integrators.nim      # Layer 1: Symplectic Euler, Velocity Verlet, Yoshida4
│       ├── rotation_dynamics.nim# Layer 1: rigid rotational dynamics
│       ├── determinism.nim      # Layer 1: canonical FNV-1a float state hashing
│       ├── collision/           # Layer 2: shapes, compound, StaticBvh, HeightField, broadphase, analytic, GJK/EPA, manifolds, queries, rotational CCD
│       ├── dynamics/            # Layer 3: arena, cache, islands, sleeping, coloring, joints, TGS_Soft, SIMD solver, Featherstone articulations, world
│       ├── soft/                # Layer 5: mesh, soft_body, SNH/bending, Cosserat rods, spatial_hash, coupling, thin_shell_ccd, XPBD
│       ├── fields/              # Layer 5: conservative force fields
│       ├── fluid/               # Layer 6: XPBD-PBF, kernels, Akinci boundaries, rheology, thermal/radiation/acoustics/PBE, 6/6 MultiPhysicsCoupler
│       └── parallel/            # Deterministic fork-join pool, SenseBarrier, LSD radix sort & hypergraph coloring
├── cg/                          # 37 validated Cartograph widgets used by the engine
├── tests/                       # 41 test files (79 suites, 612 tests) covering float32 & float64 invariants
├── benchmarks/                  # Reproducible benchmark harness & canonical scenes
├── vault/                       # Research notes (001–161), prototypes, ARCHITECTURE.md, OPEN_QUESTIONS.md, CYCLE_STATE.json
├── devlog/                      # Nightly build & research summaries
├── .github/workflows/ci.yml     # Automated CI running `nimble test`
├── nim_physics.nimble           # Nimble package manifest (`test`, `bench`, `bench_allocs`, `verify_pkg`)
├── LICENSE                      # MIT License
└── README.md
```

## Building & Testing

Requires **Nim >= 2.0.0** (developed and tested on Nim 2.4.4).

```bash
nimble test
nimble verify_pkg
nimble bench
```

## License

MIT License — Copyright (c) 2026 Ben Teigland. See [LICENSE](LICENSE).
