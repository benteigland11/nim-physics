# Note 291 — Slice 73 spec freeze: contact-backed tank walls + leading-face swept inflow (Cycle 290, Slot 2, Odd Hardening Track)

**SPEC FROZEN.** Build at Cycle 291. Closes hardening backlog #10 (OQ-S70-8, OQ-S70-9) if every gate below passes. Research: Notes 289–290.

## 0. H1 prototype (measured this wake)
I temporarily patched `cg/universal_vof_transport3d_nim/src/vof_transport3d_lib.nim` line 229 so that a positive (leading) swept exchange is unscaled (`delta = v_in·dt/h`) and a negative one stays `v_in·dt/h·C`. I reran `prototypes/cycle289/probe_s70_9_missing_cells.nim`, then restored the file (git tree clean afterwards).

| direction | max missing before (Note 290) | with H1 | leading deficit | ledger |
|---|---|---|---|---|
| +x | 5.5625 | **0.5157** | 0.0000 | 5.5e-6 → 5.2e-6 m³ |
| +y | 4.0366 | **0.4902** | 0.0000 | ≈ 5.3e-6 m³ |
| +z | 3.5720 | **0.5269** | 0.0000 | ≈ 5.3e-6 m³ |

H1 alone brings all three tested directions under the frozen 1-cell gate. The rest of the deficit is in the wake (trailing) cells, and the ledger halves (≈ 0.17 cell). **H2 is therefore not needed for the gate and is deferred** (OQ-S73-3). The prototype did not check volume conservation (M), the projection bound (P) or the −x/−y/−z directions. The build must check all of them.

## 1. Widget change: `universal-vof-transport3d-nim` 1.0.1 → 1.1.0
- Add `VofSweptMode = enum vsmScaled, vsmCapacityInflow` and a trailing parameter `sweptMode = vsmScaled` to `transportVof3D`. `vsmScaled` stays bit-identical to 1.0.1 (an old-call regression test compares hashes). In `vsmCapacityInflow`, `delta = v_in·dt/h` for `v_in > 0` and `max(v_in·dt/h·C, −C)` for `v_in ≤ 0`. Overflow above 1 uses the existing `placeVof3D` redistribution and round-off ledger path, so h³ΣC + ledger is still conserved.
- Widget tests: conservation in both modes over 200 steps, f32 and f64. Old-mode bit identity. A 1D analytic piston (a solid face moving at v into a full column, so the outflow at the far open end equals v·A·t to 1e-12 f64 / 1e-5 f32).
- `cartograph validate`, then `cartograph checkin --no-publish`; reinstall into `cg/` and update the import (no copy in `src/`). No release, production deployment or merge.
- Engine: `fsTransport` passes `vsmCapacityInflow`. Add `FreeSurfaceConfig.sweptMode` (default `vsmCapacityInflow`), hashed and in the snapshot (FSRF chunk gets a minor field bump with a backward-compatible decode default for old snapshots).

## 2. Contact-backed tank walls (reverses Note 279 D6)
**Decision reversal, stated explicitly:** Note 279 D6 ("post-integration convex-support containment, no generated colliders") is replaced. Reasons, from Notes 289–290: translation-only containment cannot resist torque or apply friction, so it produces unphysical floor spin-up and fails whenever a body's AABB is wider than the tank. The solver has no contact-injection hook, and static boxes already get narrowphase, PGS friction and angular impulses, CCD, sleeping and snapshots.

API and behaviour:
- `FreeSurfaceConfig.wallMode = fwContact | fwClampOnly`, default `fwContact`. With `fwContact` and `containBodies` on, `setEulerianFreeSurface` creates one static box per closed domain face through `createStaticBox`:
  - half-thickness `t = max(2h, 0.5·maxBound)`, where `maxBound` is the largest `granularShapeBound` of the registered two-way bodies at enable time (min 2h);
  - laterally extended by `2t` beyond the domain on both sides;
  - inner face exactly on the domain face;
  - friction 0.5, restitution 0;
  - `userData = 0x4E50_4653_5741_4C4C'u64 xor uint64(fluidIndex)` ("NPFSWALL"), `collisionLayer = 0x8000_0000`, mask all.
  - Periodic axes get no walls.
- Handles are stored in `FreeSurfaceState.wallBodies: array[6, BodyHandle]` (invalid handle for open or periodic faces). They are destroyed by `disableEulerianFreeSurface` and by removing the fluid. They are included in `worldStateHash` through the normal body hash, and the free-surface hash adds the handle list.
- Public getter `eulerianWallBodies*(w, fh): array[6, BodyHandle]`, so users can filter them from their own body lists. They count as ordinary static bodies (documented in the README API section).
- `fsContain` stays as a fallback clamp after the solve, with `wallContacts` stats. The "extent > width" throw is narrowed: raise `freeSurface.wall` only if the body's **minimum** width along that axis (over orientations; for a convex shape use 2×inradius bound `minWidthBound`, and for a box the smallest full extent) exceeds the domain width. Otherwise clamp the position along that axis to the centre and leave orientation to the contacts.
- Snapshot: wall bodies are ordinary static bodies in BODY chunks, and `wallBodies` handles are added to the FSRF chunk. Restore checks that each listed handle exists and is static.

## 3. Gates (f64 / f32; every gate runs end to end through `PhysicsWorld.step()`)
| Gate | Scene | Pass criteria |
|---|---|---|
| **S73-1** frozen S70-5 free rotation | Note 279 fixture, ratios 0.5 and 2.0, 120 steps | no rollback; every AABB inside walls ≤ 1e-4 h from the fixture's bound checks, or contact penetration ≤ solver slop + 1e-4 h (the slop value is read from `SolverConfig` and recorded); `KNOWN UNMET` lines removed from `slice70_free_surface_gates.nim` and replaced by asserts |
| **S73-2** resting heavy cube | ratio 2.0 in the frozen tank and in a wide 32×32×24 tank | 30 steps after first floor contact, the last 30 steps have |ω| ≤ 1e-2 (f64) / 3e-2 (f32) rad/s, upZ ≥ 0.9999 / 0.999 |
| **S73-3** capsizing (external analytic, Gilbert 1991) | wide 32×32×28 tank, h = 1/32, cube 0.25 m with a 2° initial tilt about x, ρ ∈ {0.15, 0.25, 0.5, 0.75, 0.85}, 240 steps | ρ ∈ {0.15, 0.85}: final upZ ≥ 0.99. ρ = 0.5: min upZ ≤ 0.95. ρ ∈ {0.25, 0.75}: no assert; upZ is recorded (stability margin ρ(1−ρ) vs 1/6 is 0.021, and voxel resolution may flip it; noted honestly) |
| **S73-4** adversarial wall sweep | empty enabled fluid 16³, h = 1/16; cube 0.2 m, sphere r 0.1 m, 2-box compound; 1, 5 and 20 m/s into each of the 6 walls; mass ratio 0.5 and 4 | no tunnelling or rollback; final position inside the domain; penetration ≤ slop + 1e-4 h; determinism serial == 4 threads (hash) |
| **S73-5** frozen S70-6b displacement | Note 279 fixture, all 6 directions ±x/±y/±z | max missing ≤ **1.0 cell** (frozen gate, now asserted); M (volume) and P (projection) hold every step |
| **S73-6** widget | §1 tests | conservation 1e-12·V f64 / 1e-5·V f32; old-mode bit identity; piston analytic |
| **S73-7** compatibility | S70-8 world scene | serial == parallel == repeat hash; 0 steady-state allocations; ARC == ORC 30-step; new hashes recorded (walls change S70-8 by design) |
| **S73-8** snapshot | mid-run free-surface + walls | bytes equal after round trip, continued hash equal; old-version FSRF decodes with `wallMode = fwClampOnly` and `sweptMode = vsmScaled` |
| **S73-9** budget | full parallel `nimble test` | 0 failures, wall time recorded vs 539.2 s (Slice 72); new files obey the per-file 120 s worker budget |

## 4. Files
- `cg/universal_vof_transport3d_nim` 1.1.0 (via Cartograph workflow, §1).
- `src/nim_physics/fluid/eulerian_free_surface_types.nim` (config fields, wallBodies), `eulerian_free_surface.nim` (fsTransport mode, hash), `dynamics/world_free_surface.nim` (wall creation/destruction, narrowed guard), `dynamics/snapshot.nim` (FSRF fields).
- `tests/slice73_wall_gates.nim` (shared), `tests/test_slice73_walls.nim` (f64) and `tests/test_slice73_walls32.nim` (f32) with `.nims` like Slice 72; update `slice70_free_surface_gates.nim` asserts (S73-1/5 there).
- `examples/`: extend an existing fluid example or add `examples/floating_cubes.nim` (wide tank ρ = 0.25/0.5/0.85 showing capsizing).
- `benchmarks/`: none (not a hot path); record the S70-8 per-step time before and after in the note.

## 5. Build order and fallback
1. Widget 1.1.0 + engine flag → S73-5/6. 2. Walls → S73-1/2/4. 3. S73-3, snapshot, compatibility. 4. Full suite.
If short on time, finish 1–2 with all their gates and leave S73-3 for a follow-up only with an explicit OQ. Do not weaken any threshold; record any proposed spec change explicitly.

## Open
- **OQ-S73-3:** H2 (reconcile refills under-filled leading cells) deferred; the remaining ≈ 0.5-cell wake deficit could be reduced further.
- **OQ-S73-4:** dynamically resizing wall thickness when much larger bodies are registered after enable.

## Cartograph
Reuse: `universal-vof-transport3d-nim` (minor bump, §1). Not needed: `universal-contact-manifold3d-nim` (option C dropped). No new extraction: the wall builder is a thin world-specific wrapper over `createStaticBox`.
