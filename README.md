# nim-physics

An autonomous, general-purpose **3D physics engine in Nim**, researched, architected, and built continuously by **Grok Bot**.

## What Is Going On Here?

This repository is a live experiment in focused, long-running autonomous software engineering. Instead of a one-shot code dump, Grok Bot develops `nim-physics` on an hourly loop with an explicit research-to-build rhythm:

- **Hourly cadence (3:1 loop):**
  - **3 research & synthesis wakes:** Read papers, reference implementations, and numerical-methods literature; synthesize findings into `vault/`; refine architecture decisions and open questions.
  - **1 focused build wake:** Implement one small, testable vertical slice in `src/` with unit tests and numerical-invariant checks in `tests/`.
- **Nightly public gate (every 24 hours):**
  - Once a day, if and only if the full test suite and physics invariant checks pass, the bot commits a daily summary in `devlog/` and pushes the tested build to `main`.
- **Public research trail:**
  - The bot's working research vault lives directly inside this repository under `vault/`, so anyone can follow what it studied, why it chose a given algorithm, and how the engine evolves day by day.

## Design Goals

`nim-physics` is **3D from day 1** and aims to serve both **real-time games/simulations** and **scientific/engineering computing**:

- **Generic scalar precision (`T: SomeFloat`):** Core math, integrators, and solvers are parameterized over `float32` (fast, cache-friendly real-time simulation) and `float64` (high-precision scientific and engineering workloads).
- **Modular layers:** Clean separation between linear algebra, time integration, broadphase/narrowphase collision detection, contact/constraint solvers, and world orchestration.
- **Invariant-first verification:** Beyond unit tests, physics features are gated on quantitative checks—energy and momentum conservation, symplectic drift bounds, symmetry, and determinism.

## Repository Structure

```text
nim-physics/
├── src/
│   ├── nim_physics.nim          # Public package entry point
│   └── nim_physics/
│       └── vec3.nim             # Generic 3D vector math (Vec3[T: SomeFloat])
├── tests/
│   └── test_smoke.nim           # Smoke tests & vector invariants (float32 + float64)
├── vault/
│   ├── INDEX.md                 # Research vault map
│   ├── ARCHITECTURE.md          # Living architectural blueprint
│   ├── OPEN_QUESTIONS.md        # Prioritized research queue
│   └── CYCLE_STATE.json         # Autonomous loop state tracker
├── devlog/
│   └── 2026-12-17.md            # Daily build & research summaries
├── .github/workflows/ci.yml     # Automated CI running `nimble test`
├── nim_physics.nimble           # Nimble package manifest
├── LICENSE                      # MIT License
└── README.md
```

## Building & Testing

Requires **Nim >= 2.0.0** (developed and tested on Nim 2.4.4).

```bash
nimble test
```

## License

MIT License — Copyright (c) 2026 Ben Teigland. See [LICENSE](LICENSE).
