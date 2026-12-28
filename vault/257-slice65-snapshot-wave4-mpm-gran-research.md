# Note 257 — Slice 65 Research (Cycle 256, Slot 0 — Odd Hardening Track): NPHY v2 Snapshot Wave 4 — MPM + GRAN

**Date:** 2026-12-28 · **Track:** Odd build slice (Hardening) · **Backlog item:** #6 (snapshot coverage), final wave
**Probe:** `vault/prototypes/slice65_wave4_probe.nim` (Nim 2.4.4, `-d:release`, `-ffp-contract=off` from root config.nims; f64 and f32)

## 1. Question and why this one
After Slice 63, `hasActiveOptionalSubsystem` (snapshot.nim:475) still returns true for exactly three cases: `w.mpmSystems.len > 0`, `w.granularSystems.len > 0` (new in Slice 64), and an anonymous aero wind. So every MPM or DEM scene still fails `saveCheckpoint`/`saveWorldBytes` with `seUnsupportedActiveSubsystem`, and rollback, replay and save games break there. Slice 65 closes backlog item 6: chunk `MPMS` (bit 11, rank 20) and chunk `GRAN` (bit 12, rank 21). After that, only the anonymous wind case (a design choice, Note 251) forces `sfPartial`.

Other Slice 65 candidates considered: DEM performance (OQ-S64-11, p95 ≈ 2.2× median) and non-finite input validation (OQ-S63-3). Snapshot coverage won because it finishes a tracked backlog item and unblocks deterministic replay for two physics layers. OQ-S64-11 stays queued for Slice 67.

## 2. State audit (source read this wake)
### 2.1 MLS-MPM (`soft/mls_mpm.nim` → widget `universal-mls-mpm3d-nim` v1.0.0, `MpmCore[T]`)
| Field | Class | Decision |
|---|---|---|
| `particles[i]`: pos, vel, C, F, mass, vol0, Jp, matIdx | STATE | serialize |
| `particleTau[i]` (MpmMat3) + `tauDirty` | **STATE** (see §3.1) | serialize |
| `stepStamp` (uint32) | STATE (stamp counter) | serialize |
| `cfg` (MpmConfig), `invH`, `materials` | CONFIG | serialize cfg + materials, recompute invH through `initMpmCore` |
| `gridM/gridP/gridV`, `activeNodes` | DERIVED (rebuilt in P2G) | not serialized |
| `nodeStamp[]` | DERIVED, but **must be zeroed on restore** (§3.2) | not serialized, zero-filled on decode |
| `MlsMpmSystem.snapPos/snapRot/snapInvIW/snapWoke` | scratch (refilled every coupled step) | not serialized |

### 2.2 Granular DEM (`granular/dem.nim`, `GranularSystem[T]`)
| Field | Class | Decision |
|---|---|---|
| pos, vel, omega | STATE | serialize |
| radius, mass, inertia, matIdx | CONFIG per grain | serialize |
| `hKey/hSpring/hRoll` (sorted contact history) | STATE (Mindlin / rolling springs) | serialize, keys as raw int64 |
| `refPos` (Verlet reference) | DERIVED-but-cadence | serialize (§3.3) |
| `cfg`, `materials`, `planes`, `rMax` | CONFIG | serialize; `pairAlpha` recomputed via `addGranularMaterial` path |
| `grid`, `pairs`, `pairStart` | DERIVED | rebuilt from `refPos` on decode |
| `dtDem`, `dtDirty` | DERIVED (pure function of config + grains) | `dtDirty = true` on decode |
| `force/torque`, `nKey/nSpring/nRoll`, `order` | per-step scratch (cleared in `demStepBegin`) | not serialized |
| `stats` | diagnostics | serialize the 5 counters so `granularStats` is the same after restore (cheap) |
| `snapPos/snapRot/snapInvIW/bodyImp*/bodyTouched` | coupling scratch | not serialized |

## 3. Probe results (measured this wake, nothing estimated)
Setup: MPM 20³ grid, h = 0.05, one 0.3 m box of particles at 0.025 m spacing (1331 particles f64, 1584 f32), initial v = (0.5, −1, 0.2), dt = 1/120. Run 30 steps, snapshot by deep copy, run 20 more steps (reference), then restore and replay 20 steps under each recipe. Bit-exact means every particle's pos, vel, C, F and Jp is identical.

### 3.1 `particleTau` must be serialized (resolves the second half of OQ-S63-2)
`projectAndComputeTau` takes `var MpmParticle` and **re-projects F** onto the yield surface. Re-running it on an already-projected particle is not idempotent in floating point:
| Material | f64: tau mismatches / F changed | f32: tau mismatches / F changed | replay with `tauDirty = true` |
|---|---|---|---|
| elastic | 0 / 0 of 1331 | 0 / 0 of 1584 | bit-exact |
| snow (Stomakhin 2013) | 1331 / 1331 | 1584 / 1584 | **diverges** |
| sand (Drucker–Prager) | 892 / 1201 | 1146 / 1584 | **diverges** |
| von Mises | 1331 / 1331 | 1584 / 1584 | **diverges** |
With `particleTau` + `tauDirty` restored into a fresh core, all 8 cases (4 materials × 2 precisions) replay bit-exact. **Decision:** serialize `particleTau` (9 scalars/particle) and `tauDirty`. Also close a **hash gap**: `hashMpmSystem` (mls_mpm.nim:152) hashes pos/vel/Jp/F/C but not `particleTau`, `tauDirty` or `stepStamp`, so two worlds that will diverge can hash equal. This is the same gap class that S63 closed for articulations.

### 3.2 The grid-stamp aliasing trap is real (resolves the first half of OQ-S63-2)
An in-place rollback restores `stepStamp = S` while `nodeStamp[]` still holds future stamps up to S_future. In P2G, a node whose stale stamp equals the new stepStamp is neither reset nor added to `activeNodes`, so leftover mass and momentum leak in and that node skips the grid update.
- Identical replay: bit-exact in 8/8 cases, because the same nodes get re-stamped. **That is why a naive same-input rollback test cannot catch this.**
- **Divergent replay** (after restoring, add (+0.8, −1.5, 0) m/s to every particle, as in rollback with corrected input), compared with a fresh core given the same perturbation:
  - elastic f64: 6 nodes carry stamp S+1 → **stale-stamp replay diverges**; zeroed stamps → bit-exact.
  - sand f64: 5 nodes carry stamp S+1 → **diverges**; zeroed → bit-exact.
  - other 6 cases: 0 nodes at S+1 in this window → both bit-exact, but only by luck of the window.
- **Decision:** on decode, zero-fill `nodeStamp` and set `activeNodes.len = 0`. Keep the serialized `stepStamp` (zeroed stamps make any stamp value safe). Gate S65-3 must use a **divergent** replay.

### 3.3 GRAN: the Verlet list can be rebuilt; `refPos` keeps the rebuild cadence
288 polydisperse grains (r = 1.0–1.24 cm, glass with E × 1e-3, e = 0.8, μ = 0.4, μ_r = 0.05) on a floor plane, dt = 1/240, dtDem = 4.149e-5 s. Snapshot at step 40, reference at step 70 (rebuilds 68 → 141 f64, 68 → 139 f32; history 94 / 92 contacts).
| Recipe | f64 | f32 |
|---|---|---|
| A: fresh system, state + history, list rebuilt from **current pos** | bit-exact | bit-exact |
| B: fresh system, state + history, list rebuilt from **serialized refPos** | bit-exact; list (pairs + pairStart) bit-equal to the saved list | same |
| C: in-place rollback into the advanced system using recipe B + `dtDirty = true` | bit-exact | bit-exact |
A works because the list is canonically sorted by (a, b) and is a superset of touching pairs, so force-summation order does not depend on when the list was built. **Decision: recipe B** anyway. It costs 3 scalars per grain and keeps `stats.neighborRebuilds` and rebuild timing (performance) identical after restore, at no correctness risk. Decode must **not** bump `stats.neighborRebuilds`: restore stats after the rebuild.

## 4. Proposed wire layout (draft; Slot 2 freezes it)
- `SnapshotSubsystem` += `ssMpm` (bit 11 → `MPMS`, rank 20) and `ssGranular` (bit 12 → `GRAN`, rank 21). `NumChunkRanks` 20 → 22. Mask 0x7FF → 0x1FFF (computed from `high(SnapshotSubsystem)` as in Slice 61).
- **Trap T1 (from Note 256):** test_slice63 uses **bit 12** as its "unknown mask bit" fuzz probe. Move it to the first bit above `high(SnapshotSubsystem)` (computed, not the literal 13), so future waves do not repeat this trap.
- `MPMS` per system: cfg (12 fields), materials (kind + 7 scalars each), nP, then per particle pos3 vel3 C9 F9 mass vol0 Jp matIdx + tau9; tauDirty, stepStamp. ≈ 34 scalars + i32 ≈ 276 B/particle f64 (≈ 140 B f32). 10k particles ≈ 2.7 MB f64. Grid not stored.
- `GRAN` per system: cfg (9 fields), materials (7 scalars), planes (7 scalars), rMax, per grain pos vel omega refPos (12) + radius mass inertia (3) + matIdx; history count + (int64 key, spring3, roll3); stats (5). ≈ 15 scalars + i32 per grain + 7 scalars + i64 per contact.
- Decode validation (no mutation on error, same as earlier waves): non-finite scalars → `seCorrupt`; matIdx out of range; history keys not strictly increasing, or naming a grain ≥ n (wall keys use the negative half of the key, so validate both halves); MPM grid dims ≤ 0 or nx·ny·nz above a cap; nodeStamp size must equal nx·ny·nz after `initMpmCore`.
- After wave 4, `hasActiveOptionalSubsystem` keeps only `aeroWindAnonymous`. Update the comment and `coveredSubsystems`.

## 5. Draft gates S65-1..9 (f64 + f32 each)
1. **S65-1 round trip:** MPM (each of the 4 materials) and GRAN worlds save → load → save give byte-identical buffers; `hashWorld` is equal.
2. **S65-2 identical replay, end-to-end through `PhysicsWorld.step()`:** a mixed world (rigid bodies + 1 MPM system coupled to a dynamic box + 1 granular system coupled to a dynamic box) saved at step k replays N = 60 steps bit-exact against the uninterrupted run, both into a fresh world and in place.
3. **S65-3 divergent in-place rollback (stamp trap):** after an in-place restore, apply an impulse to the coupled box and perturb MPM particle velocities. The result must equal a fresh-world load with the same perturbation. A control with stamp zeroing disabled (test-only define) must diverge, proving the gate can detect the trap.
4. **S65-4 plastic tau:** snow/sand/von Mises restored into a fresh world are bit-exact. A planted control that skips tau (forces `tauDirty`) must diverge.
5. **S65-5 hash gap:** two MPM worlds that differ only in `particleTau[0]` (and separately `stepStamp`) hash different after the fix.
6. **S65-6 GRAN cadence:** `granularStats` (including neighborRebuilds) is identical between the replayed and reference runs, and decoding does not increment rebuilds.
7. **S65-7 adversarial sweep:** grain counts {1, 64, 1000}, radius ratios {1, 3}, stiffnessScale {1e-4, 1e-2}, MPM particles {0, 1, ~5k}, snapshot at steps {0, 1, 37}. All bit-exact. Empty systems round-trip.
8. **S65-8 corruption fuzz:** truncate, bit-flip and mutate the MPMS/GRAN payloads (bad matIdx, unsorted history, NaN, huge grid) → typed error, and the target world is unchanged (hash before == after).
9. **S65-9 coverage:** with MPM + GRAN active (no anonymous wind), `saveCheckpoint` succeeds without `allowPartial` and `sfPartial` is clear. The unknown-bit probe uses the computed first-free bit.
Regression: existing test_slice57/61/63 must stay green after the bit-12 probe moves. Full parallel `nimble test`; `nimble verify_pkg` (clean install + external import) stays green.

## 6. Cartograph (searched this wake: `.cartograph/library/universal/*`, no physics department; departments present: woodworking, modeling, modeling-sendcutsend-dfm-python)
- **Reuse:** `universal-binary-codec-nim` v1.0.0 (chunk writer/reader, already imported by snapshot.nim as `cgCodec`), `universal-fp-state-hash-nim` (hash-gap fix), `universal-gen-arena-nim` (slot snapshot), `universal-spatial-hash3d-nim` v1.1.0 (Verlet rebuild on decode, reached through `rebuildNeighbors`).
- **Widget patch candidate:** `universal-mls-mpm3d-nim` v1.0.0 → v1.1.0 adds `resetGridStamps(core)` (zero nodeStamp, clear activeNodes) and documents that `projectAndComputeTau` is not idempotent for plastic materials. It is generic MPM rollback hygiene, so it belongs in the widget, not in snapshot.nim. Build via `cartograph create`/version bump → validate → checkin; never edit `.cartograph/library`.
- **No new extraction:** the chunk encoders are engine-specific. OQ-S63-4 (`NamedFnRegistry`) still has only one consumer.

## 7. Open items for Slot 1 (Cycle 257)
- Poison probe (as in Notes 242/250) for MPMS/GRAN through **world** `step()` with rigid coupling, to confirm that nothing else read by the coupled path (`w.mpmSystems[si].snapWoke`, granular `bodyTouched`) carries state across steps.
- Confirm wall-contact history keys for rigid bodies use body **handles**, not dense indices, so they stay valid after a handle-validated restore (otherwise remap or reject).
- Measure MPMS/GRAN encode/decode cost relative to a step (S63-6 precedent: EMAG restore was 13.75% of a step).
- Why does f32 `addParticleBox` emit 1584 particles against 1331 for f64 on the same box? Probably a float32 loop-bound rounding in the widget. Note it as a widget defect candidate (OQ-S65-1).

## References
- Hu, Fang, Ge, Qu, Zhu, Pradhana, Jiang (2018). *A Moving Least Squares Material Point Method with Displacement Discontinuity and Two-Way Rigid Body Coupling.* ACM TOG 37(4).
- Stomakhin, Schroeder, Chai, Teran, Selle (2013). *A Material Point Method for Snow Simulation.* ACM TOG 32(4).
- In-repo: Notes 228 (NPHY v2), 244 (wave 2), 249–252 (wave 3, OQ-S63-2), 253–256 (granular DEM).
