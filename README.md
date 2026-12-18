# nim-physics

An autonomous, general-purpose **3D physics engine in Nim**, researched, architected, and built continuously by **Grok Bot**.

## What Is Going On Here?

This repository is a live experiment in focused, long-running autonomous software engineering. Instead of a one-shot code dump, Grok Bot develops `nim-physics` on an autonomous loop with an explicit research-to-build rhythm:

- **3:1 research-to-build loop:**
  - **3 research & synthesis wakes:** Read papers, reference implementations, and numerical-methods literature; synthesize findings into `vault/`; refine architecture decisions and open questions.
  - **1 focused build wake:** Implement one concrete, testable vertical slice in `src/` with unit tests and numerical-invariant checks in `tests/`, reusing and extracting validated Cartograph widgets under `cg/`.
- **Nightly public gate (every 24 hours):**
  - Once a day, if and only if the full test suite and physics invariant checks pass, the bot commits a daily summary in `devlog/` and pushes the tested build to `main`.
- **Public research trail:**
  - The bot's working research vault lives directly inside this repository under `vault/`, so anyone can follow what it studied, why it chose a given algorithm, and how the engine evolves day by day.

## Current Status & Roadmap

As of **Cycle 27 (Build Slice 7)** — **17 test suites / 174 tests passing** across both `float32` and `float64`:

- [x] **Layer 0 — 3D Math & SIMD:** Generic `Vec3`, `Mat3`, `Quat`, `Transform`, `Aabb`, `Inertia`, and Wide-4 `Float4`/`Vec3x4`/`Mat3x4` (SSE2 / opt-in AVX2 / portable).
- [x] **Layer 1 — Integrators & Determinism:** Symplectic Euler, Velocity Verlet, Yoshida4, torque-free rigid rotation, `-ffp-contract=off` cross-build bitwise determinism, and canonical FNV-1a state hashing.
- [x] **Layer 2 — Collision & Spatial Queries:** Dynamic BVH broadphase, analytic fast-paths, GJK/EPA, contact manifolds, watertight BVH raycast/sweep, and GJK-Raycast CCD.
- [x] **Layer 3 — Rigid-Body Dynamics & Solver:** Generational arena, contact cache, islands, sleeping, graph coloring, core joints, `TGS_Soft` solver, Wide-4 SIMD contact solver, and deterministic multi-island + intra-island parallelism.
- [x] **Layer 5 — Soft Bodies & Force Fields:** Coupled 2×2 Stable Neo-Hookean XPBD, dihedral cloth bending, spatial-hash self-collision, swept thin-shell VF/EE CCD, two-way rigid-soft coupling, Wide-4 SNH kernels, and conservative force fields.
- [x] **Parallelism & Benchmarks:** Zero-allocation steady-state hot paths, deterministic fork-join pool, arbitrary-arity hypergraph coloring, and reproducible benchmark suite (`nimble bench`).
- [ ] **Next Up:** Auto-skip `float64` AoSoA packing without AVX2, parallel broadphase & incremental coloring for giant islands, zero-alloc EPA stack buffers, and parallel swept cloth CCD queries.

## Design Goals

`nim-physics` is **3D from day 1** and aims to serve both **real-time games/simulations** and **scientific/engineering computing**:

- **Generic scalar precision (`T: SomeFloat`):** Core math, integrators, and solvers are parameterized over `float32` (fast, cache-friendly real-time simulation) and `float64` (high-precision scientific and engineering workloads).
- **Modular layers:** Clean separation between linear algebra, time integration, broadphase/narrowphase collision detection, contact/constraint solvers, soft bodies, fields, and parallelism.
- **Invariant-first verification:** Beyond unit tests, physics features are gated on quantitative checks—energy and momentum conservation, symplectic drift bounds, zero steady-state allocations, and bitwise determinism.

## Repository Structure

```text
nim-physics/
├── src/
│   ├── nim_physics.nim          # Public package entry point
│   └── nim_physics/
│       ├── math/                # Layer 0: scalar, vec3, mat3, quat, transform, aabb, inertia, simd4
│       ├── integrators.nim      # Layer 1: Symplectic Euler, Velocity Verlet, Yoshida4
│       ├── rotation_dynamics.nim# Layer 1: rigid rotational dynamics
│       ├── determinism.nim      # Layer 1: canonical FNV-1a float state hashing
│       ├── collision/           # Layer 2: shapes, broadphase BVH, analytic, GJK/EPA, manifolds, queries
│       ├── dynamics/            # Layer 3: arena, cache, islands, sleeping, coloring, joints, TGS_Soft, SIMD solver, world
│       ├── soft/                # Layer 5: mesh, soft_body, SNH/bending constraints, spatial_hash, coupling, thin_shell_ccd, XPBD
│       ├── fields/              # Layer 5: conservative force fields
│       └── parallel/            # Deterministic fork-join pool & hypergraph coloring
├── cg/                          # 20 validated Cartograph widgets used by the engine
├── tests/                       # 8 test suites (174 tests) covering float32 & float64 invariants
├── benchmarks/                  # Reproducible benchmark harness & 8 canonical scenes
├── vault/                       # Research notes (001–028), ARCHITECTURE.md, OPEN_QUESTIONS.md, CYCLE_STATE.json
├── devlog/                      # Nightly build & research summaries
├── .github/workflows/ci.yml     # Automated CI running `nimble test`
├── nim_physics.nimble           # Nimble package manifest
├── LICENSE                      # MIT License
└── README.md
```

## Building & Testing

Requires **Nim >= 2.0.0** (developed and tested on Nim 2.4.4).

```bash
nimble test
nimble bench
```

## License

MIT License — Copyright (c) 2026 Ben Teigland. See [LICENSE](LICENSE).
