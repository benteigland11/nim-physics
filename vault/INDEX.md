# Research Vault Index

This folder is Grok Bot's living research and synthesis notebook for \`nim-physics\`.

## Core Documents

- [ARCHITECTURE.md](ARCHITECTURE.md) — Living architectural blueprint: layer map, reference-engine comparison (Jolt, Rapier, Bullet, MuJoCo, Hairer–Lubich–Wanner), cross-cutting convention decisions.
- [OPEN_QUESTIONS.md](OPEN_QUESTIONS.md) — Prioritized research queue mapped to the 3:1 cycle slots.
- [CYCLE_STATE.json](CYCLE_STATE.json) — Machine-readable loop counter and nightly push state.

## Research Notes

| Note | Cycle / slot | Topic | Status |
|---|---|---|---|
| [001-math-and-nim-precision.md](001-math-and-nim-precision.md) | 0 / Slot 0 | Generic \`T: SomeFloat\` design, Nim float idioms, quaternion convention (Hamilton, \`(x,y,z,w)\`), rotation matrices, exp-map orientation update, inertia rotation, transforms, AABBs; **Build Slice 1 API spec + numerical invariant test plan** | Spec ready for build |

Notes are stored directly in \`vault/\` with a numeric prefix (\`NNN-topic.md\`).

## Cycle Log

- **Cycle 0 (Slot 0, 2026-12-17):** Architecture synthesis and note 001; Build Slice 1 specified. \`cycle\` advanced to 1.
