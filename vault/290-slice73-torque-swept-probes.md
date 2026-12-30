# Note 290 — Slice 73 probes: floor-torque source (OQ-S73-2), swept-volume deficit location (OQ-S70-9), wall-model hook (OQ-S73-1) (Cycle 289, Slot 1, Odd Hardening Track)

Continues Note 289. All numbers were measured this wake (f64, -d:release).

## 1. Floor torque source (OQ-S73-2) — `prototypes/cycle289/probe_s73_torque_source.nim`
Same S70-5 fixture as Note 289 (20×12×24, h = 1/32, 0.25 m cube), with `freeSurface.config.buoyancyCorrection` toggled.

| case | |ω| step 30 / 40 / 50 / 60 | outcome |
|---|---|---|
| ratio 2.0, correction **on** | 0.084 / 0.412 / 2.32 / 2.45 rad/s | `freeSurface.wall` at step 70 |
| ratio 2.0, correction **off** | 0.043 / 0.234 / 1.43 / 2.35 rad/s | `freeSurface.wall` at step 75 |
| ratio 0.5, correction **off** | 0.22 / 0.66 / 1.09 / 1.55 rad/s; upZ oscillates 0.36–0.75 | completes 120 steps (no wall contact) |

**Conclusion:** the geometric-minus-voxel correction speeds up the spin-up but is **not** its source. The ratio-2 cube still tips over on the floor with the correction off. The floor gives no angular or frictional reaction, so any small asymmetric pressure torque integrates freely. The fix is the wall model (OQ-S73-1). The correction can stay as it is. Ratio 0.5 without the correction survives 120 steps only because its tumbling happens to stay narrower than the tank; that does not make it stable.

## 2. Where the S70-9 missing liquid is — `prototypes/cycle289/probe_s70_9_missing_cells.nim`
S70-6b fixture (24×16×24, h = 1/32, kinematic 0.25 m cube at 0.2 m/s, pool 0.50 m). Deficit Σ(1−C) over underwater non-solid cells, split by location relative to the body box (within 1.5 h):

| axis/dir | final missing (cells) | leading face | trailing face | lateral | far |
|---|---|---|---|---|---|
| +x (24 steps) | 5.5625 | 4.20 | 0.42 | 0.73 | 0.22 |
| +y (18 steps) | 4.0366 | 2.32 | 0.71 | 0.55 | 0.46 |
| +z (18 steps) | 3.5720 | 2.54 | 0.55 | 0.42 | 0.05 |

The ledger stays around 1.1–1.5e-5 m³ (≈ 0.4–0.5 cell of 3.05e-5 m³) throughout. `displaced` jumps only when the raster covers a new layer (steps ≈ 12 and 20 for +x).

**Finding:** the deficit sits mostly on the **leading** face (60–75 %), not in the wake as Note 280 assumed. Code reading: `cg/universal_vof_transport3d_nim` `transportVof3D` line 229 computes the swept exchange as `delta = inwardVelocity·dt/h·C_before` for **both** signs. On the leading face the solid pushes displaced liquid into the cell, but the added volume is scaled by the cell's current fraction, while donor-cell or compressive advection carries liquid out at the full face velocity. A leading cell that drops below 1 therefore keeps losing liquid. `fsReconcile` returns the newly-covered volume and the ledger only to *uncovered* (wake) cells, never to under-filled leading cells.

**Hypotheses for the build (to verify, not yet proven):**
- **H1 (main):** leading-face exchange should be unscaled, `delta = v_in·dt/h` limited by free capacity (1 − C), with any overflow going to the ledger. Keep the C-scaling only for the trailing (negative) side, which is a drain limited to −C. This needs a new widget version (`universal-vof-transport3d-nim` 1.x → minor bump with an opt-in mode, so the old mode stays bit-identical for other users).
- **H2:** `fsReconcile` should give pending volume and ledger to under-filled underwater cells adjacent to movable solids, including leading ones, not only uncovered cells.
- **H3:** check the ledger-carried ~0.45 cell separately; it counts against the 1-cell gate.

## 3. Wall-model hook (OQ-S73-1)
- No generic contact-injection API exists in `solver.nim` (`solveContacts*` at line 358 consumes narrowphase manifolds). Option C would need a new hook through the contact cache.
- Option B is supported by existing public API: `createStaticBox*` (world.nim:731) and the static-terrain bodies (`createStaticTriMeshBody`, `createHeightFieldBody`) already go through normal narrowphase, PGS friction and angular impulses, CCD and snapshots.
- **Recommendation for the spec freeze:** option B. When `containBodies` is on and the domain has closed faces, the world creates 6 static wall boxes (thickness = max(4h, largest registered body bound)) placed outside each closed face, records their handles in the free-surface state (snapshot plus hash), and removes them on disable. `fsContain` stays as a fallback clamp, and the "extent > width" throw only fires when the body truly cannot fit in any orientation (its minimum width > tank width). This reverses frozen decision D6 of Note 279; Cycle 290 must state that reversal explicitly.

## Cartograph
- Reuse: `universal-vof-transport3d-nim` (needs a minor version with the H1 leading-face mode; check it in after `cartograph validate`, without publishing). `universal-contact-manifold3d-nim` is no longer needed if option B is chosen. Box-vs-box contacts already use the engine narrowphase.
- No new extraction candidates beyond the VOF widget bump.

## Next (Cycle 290, Slot 2): spec freeze
API for generated walls (handles, filter, snapshot), the H1/H2 algorithm, gates G1–G4 from Note 289 plus G5 (S70-6b missing ≤ 1.0 cell in all 6 directions, both precisions), the test file layout, and the time-budget impact.
