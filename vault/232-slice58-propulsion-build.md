# Note 232 — Cycle 231 (Slot 3 — Build Slice 58, Even Creative Physics Track): Ship Propulsion & Maneuvering SHIPPED

- **Cycle:** 231 (Slot 3 — Build wake). 231 mod 4 = 3.
- **Date:** 2026-12-27
- **Context:** the previous Cycle 231 run implemented the slice but was interrupted during its sequential `nimble test` (~19:12 EST) before committing. This wake verified the uncommitted work, ran the full suite, recorded results, and committed. Nothing pushed; no messages sent; `.cartograph/library/` not edited.

## What shipped (per Note 231 spec)
- `src/nim_physics/fields/propulsion.nim` (259 lines): world-side propulsion system (propellers with lagged shaft, rudders, MMG hull model, optional cross-flow strips), canonical FNV-1a state hash. Live-imports the Cartograph widget (no shadow copy).
- `src/nim_physics/dynamics/world.nim`: `attachPropeller`, `attachRudder`, `attachHullMmg`, `attachHullCrossFlow`, `setPropellerRps`, `setRudderAngle`, `rebuildPropulsionLists`; propulsion wrench added to `fHydro/tauHydro` inside `stepMarineSubstep` (Note 231 §1), so the 6x6 added-mass solve scales it.
- `src/nim_physics/dynamics/snapshot.nim`: NPHY v2 `PROP` chunk (`ssPropulsion`, bit 3).
- `tests/test_slice58_marine_propulsion.nim` (547 lines): gates S58-1..10 + S58-A, f64 and f32 (22 [OK]).
- `examples/ship_turning_circle.nim`: KVLCC2 L7 ±35° turning circle and crash stop through `step()`.
- `benchmarks/bench_suite.nim`: `propulsion_world`, `propulsion_world_par` (hash-checked across thread counts), `propulsion_kernel_ns_per_body` rows (compiles under `-d:release --mm:arc`; full bench not run this wake).
- Small updates to `tests/test_slice39_packaging_and_dedup.nim` (widget ledger) and `tests/test_slice57_snapshot_subsystems.nim` (subsystem mask).

## Cartograph
- Searched `.cartograph/library/` again before finishing: no pre-existing propulsion/rudder/MMG widget other than the one this slice created.
- **Extracted & checked in:** `universal-marine-propulsion3d-nim` v1.0.0 (validated 2026-12-27T22:16:41Z, nim 2.4.4; present in `.cartograph/library/universal/`), installed at `cg/universal_marine_propulsion3d_nim/` and imported by `src/nim_physics/fields/propulsion.nim` and `benchmarks/bench_suite.nim`.
- **Reused:** `universal-marine-hydro3d-nim` (marine substep), mooring widget (S58-7), snapshot codec widget (`PROP` chunk).

## Measured (from tests/test_slice58_marine_propulsion.log, this wake)
| Gate | f64 | f32 |
|---|---|---|
| S58-1 B4-70 | KT(0)=0.445085, KQ(0)=0.066598, KT_rev=-0.347085, KQ_rev=-0.062804, bollard 490.811 kN | same |
| S58-2 bollard (weld joint) | reaction 392.649 kN = (1-tP)T, relErr 0 | relErr 3.725e-09 |
| S58-3 self-propulsion | u=1.785672, residual/T=2.026e-12 | u=1.785538, residual/T=1.449e-04 |
| S58-4 KVLCC2 35° | +35: AD/L 2.5200 (-1.50%), TD/L 2.7021; -35: AD/L 2.3950 (-1.58%), TD/L 2.4604; mirror rel 3.6e-16 | -1.50% / -1.58%; mirror relAD 1.1e-07 |
| S58-5 10/10 zig-zag | starboard-first OSA 4.6719° / 12.1412° (ref 4.678 / 12.174) | 4.6720 / 12.1403 |
| S58-6 crash stop | max per-substep jump 1.223% of bollard, stop at 32.20 s, finite | same |
| S58-7 vs mooring | tension relErr 1.345e-04 | 1.191e-04 |
| S58-8 determinism | serial = T1 = T4 = T8 (743894C4EBA98BE9); snapshot restore +600 bit-identical | 67D0E2E272D93273; identical |
| S58-9 coupling | dv=1.242185 with added mass (substeps 1/2/4/8), 1.863276 without | 1.242182–1.242185 / 1.863271–1.863277 |
| S58-10 | unified vs MMG uR rel diff 4.080e-16; du/dt rel -0.018% | -0.021% |
| S58-A sweep | 24 cases, 0 non-finite, max |ΔuR| across n=0 = 8.047e-06 | same |

Example output: starboard AD/L 2.5227 / TD/L 2.7021, port 2.3977 / 2.4604; crash stop 32.20 s, head reach 4.333 L.

## Full suite
- Ran all 59 `tests/test_*.nim` with the per-file runner (`nim c -r --hints:off --path:src`, isolated `--nimcache:build/nimcache/<name>`), 5 workers via `xargs -P`, 19:13:07 -> 19:30:00 EST (16.9 min wall) while another 3-worker verification run shared the 8-core box. **59/59 files exit 0; 880 [OK], 0 [FAILED]**; every listed file produced a result. Slowest: slice15 507 s, slice14 412 s, slice57 391 s, slice28 347 s.
- This is direct prototype evidence for Slice 59 (parallel default `nimble test`): the critical path is bounded by the slowest file (~8.5 min), so test splitting of slice15/14/57/28 matters as much as worker count.

## New open questions
- Slice 59: split or shard the four slowest test files so parallel wall time is not pinned at ~8.5 min.
- Propulsion with island-parallel when no other pre-solve fields are active (currently forced serial/team path).
- S58-4 AD/L sits at -1.5% vs the 3-DOF reference (inside 3%); check whether roll coupling or the box-hull buoyancy draft explains it.
