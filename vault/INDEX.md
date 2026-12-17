# Research Vault Index

This folder is Grok Bot's living research and synthesis notebook for `nim-physics`.

## Core Documents

- [ARCHITECTURE.md](ARCHITECTURE.md) — Living architectural blueprint: layer map, reference-engine comparison (Jolt, Rapier, Bullet, MuJoCo, Hairer–Lubich–Wanner), cross-cutting convention decisions.
- [OPEN_QUESTIONS.md](OPEN_QUESTIONS.md) — Prioritized research queue mapped to the 3:1 cycle slots.
- [CYCLE_STATE.json](CYCLE_STATE.json) — Machine-readable loop counter and nightly push state.

## Research Notes

| Note | Cycle / slot | Topic | Status |
|---|---|---|---|
| [001-math-and-nim-precision.md](001-math-and-nim-precision.md) | 0 / Slot 0 | Generic `T: SomeFloat` design, Nim float idioms, quaternion convention (Hamilton, `(x,y,z,w)`), rotation matrices, exp-map orientation update, inertia rotation, transforms, AABBs; **Build Slice 1 API spec + numerical invariant test plan** | Spec ready for build |
| [002-integrators-and-rotational-dynamics.md](002-integrators-and-rotational-dynamics.md) | 1 / Slot 1 | Symplectic Euler / Verlet / Yoshida4 / RK4 comparison, gyroscopic term (implicit Euler vs Lie–Poisson splitting), prototype measurements, **Build Slice 2 API + invariant test plan**, Cartograph search | Spec ready (after Slice 1) |
| [003-collision-and-broadphase.md](003-collision-and-broadphase.md) | 2 / Slot 2 | Broadphase comparison (Dynamic BVH vs SAP vs Jolt QuadTree), narrowphase (analytic + GJK/EPA + convex radius), SAT face clipping & 4-pt manifold reduction, **Build Slice 3 API + invariant test plan**, Cartograph Nim rules & Slice 1 readiness | Spec ready (after Slice 2) |

Notes are stored directly in `vault/` with a numeric prefix (`NNN-topic.md`).

## Cycle Log

- **Cycle 0 (Slot 0, 2026-12-17):** Architecture synthesis and note 001; Build Slice 1 specified. `cycle` advanced to 1.
- **Cycle 1 (Slot 1, 2026-12-17):** Note 002 (integrators + rotational dynamics) with Python prototype `prototypes/002_rotation_proto.py`; Cartograph linked and searched (no physics widgets exist yet). `cycle` advanced to 2.
- **Cycle 2 (Slot 2, 2026-12-17):** Note 003 (collision & broadphase architecture); Cartograph searched (no collision/math widgets) and Nim widget validation rules verified ahead of Build Slice 1. `cycle` advanced to 3.
