# Note 259 — Slice 65 Spec Freeze (Cycle 258, Slot 2 — Odd Hardening Track): NPHY v2 Snapshot Wave 4 — MPMS / GRAN

**Status: SPEC FROZEN.** Inputs: Note 257 (state audit, tau and stamp probes) and Note 258 (world poison probe, wall keys, cost, addParticleBox defect). Everything below was checked against the source this wake (snapshot.nim, world.nim, dem.nim, mls_mpm.nim, widget mls_mpm3d_lib.nim, tests 53/57/61/63/42).

## 1. Enum, ranks, masks
- `SnapshotSubsystem` += `ssMpm` (bit 11 → tag `MPMS`) and `ssGranular` (bit 12 → tag `GRAN`). The rank formula stays `9 + ord(s)`, so MPMS is rank 20 and GRAN is rank 21. `tagRank` adds both. `NumChunkRanks` 20 → 22. `SubsystemMaskBits` is already computed from `high(SnapshotSubsystem)` and becomes 0x1FFF automatically. `walkChunks` needs no logic change (it loops over `SnapshotSubsystem`).
- `coveredSubsystems`: add `ssMpm` when `w.mpmSystems.len > 0` and `ssGranular` when `w.granularSystems.len > 0`. These are systems, not particles, so an empty system round-trips (S65-7).
- `hasActiveOptionalSubsystem` keeps only `aeroWindAnonymous(w)`. Update the module doc header (lines 12–20) and the encodeWorld comment.

## 2. MPMS payload (one chunk per world, F = putFloat[T])
```
u32 systemCount
per system:
  i32 nx, ny, nz; F origin.xyz; F h; F gravity.xyz; F cflFactor; F minSubstepDt; i32 maxSubsteps
  F wallFriction; F wallRestitution; i32 boundaryPad; i32 couplingSweeps; u32 collisionMask
  u32 materialCount;  per material: u8 kind; F mu0, lam0, thetaC, thetaS, xi, alphaDP, sigmaY
  u32 particleCount;  per particle: F pos.xyz, vel.xyz, C(c0,c1,c2), F(c0,c1,c2), mass, vol0, Jp; i32 matIdx
  u32 tauCount (0 or particleCount);  per tau: F c0.xyz, c1.xyz, c2.xyz
  bool tauDirty; u32 stepStamp
```
**Decode:**
1. Read everything into staging seqs and validate.
2. Build the system with `initMlsMpmSystem[T](cfg)`. This recomputes `invH` and sizes the grid and `nodeStamp` to nx·ny·nz.
3. Assign `materials`, `particles`, `particleTau`, `tauDirty` and `stepStamp` directly. Do not use `addParticle`, which would re-derive values.
4. Call widget `resetGridStamps(core)`. Snap buffers start empty; the coupled step resizes them.
5. Commit to `w.mpmSystems` only after every system decodes.

**Hash-gap fix:** `hashMpmSystem` adds `stepStamp`, `tauDirty`, `particleTau.len` and every tau entry, in that order after the particles. No golden literals; gate S65-5 is relational.

## 3. GRAN payload
```
u32 systemCount
per system:
  F stiffnessScale; i32 stepsPerContact; F vRef; F skin; F gravity.xyz; bool useWorldGravity; bool collideWithBodies; u32 collisionMask
  u32 materialCount;  per material: F youngs, poisson, density, restitution, friction, rollingFriction, rollingStiffness
  u32 planeCount;     per plane: F point.xyz, normal.xyz, friction
  u32 grainCount;     per grain: F pos.xyz, vel.xyz, omega.xyz, refPos.xyz, radius, mass, inertia; i32 matIdx
  u32 historyCount;   per entry: u64 key (bit cast of int64); F spring.xyz, roll.xyz
  u64 contacts, wallContacts, neighborRebuilds, demSteps; F maxOverlapRatio
```
**Decode (staging, then commit):**
1. Pre-validate the config and materials with the **same predicates** as `initGranularSystem` and `addGranularMaterial`, so no ValueError can escape. Return `seCorrupt` instead.
2. `initGranularSystem(cfg)`, then `addGranularMaterial` per material. This recomputes `pairAlpha` through the f64 `alphaForRestitution` path, which is deterministic.
3. Assign planes **directly**: `addGranularPlane` re-normalizes, and normalizing a unit vector is not guaranteed bit-identical.
4. Assign every per-grain seq directly: pos, vel, omega, radius, mass, inertia, matIdx, refPos. Size force and torque to n with zeros.
5. Recompute `rMax` as a running max in grain order (same as `addGrain`).
6. Copy the history arrays.
7. Rebuild the Verlet list from refPos (swap pos and refPos, call `rebuildNeighbors`, swap back), then restore `stats` so the rebuild is not counted.
8. Set `dtDirty = true`.

## 4. Decode validation → typed errors, target world untouched (hash before == after)
- Any non-finite float → `seCorrupt`. Bit-patterns must round-trip, so no NaN payloads in state.
- MPM: nx, ny, nz ≥ 1; nx·ny·nz ≤ `maxMpmGridNodes`; h > 0; material kind in the enum; `matIdx` in [0, materialCount); tauCount ∈ {0, particleCount}; mass > 0; vol0 > 0.
- GRAN: config predicates as in step 1; radius, mass and inertia > 0; `matIdx` in range.
- **History keys:** strictly increasing (sorted, no duplicates). The high half a must satisfy 0 ≤ a < grainCount. The low half: b ≥ 0 means a grain with a < b < grainCount (`demPairForces` emits a < b; confirm the key order at build time). b < 0 means wall index w = −1 − b < planeCount + bodyCount, where bodyCount is the restored arena's dense length. **Decode GRAN after AREN** (rank order already guarantees this).
- Counts are checked against the new limits **before** allocation (`rdCount` pattern).
- **New `SnapshotLimits` fields with defaults:** maxMpmSystems 256, maxMpmParticles 1 shl 22 (total), maxMpmMaterials 256, maxMpmGridNodes 1 shl 24, maxGranularSystems 256, maxGrains 1 shl 22 (total), maxGranularMaterials 256, maxGranularPlanes 4096, maxGranularHistory 1 shl 24 (total).

## 5. Widget `universal-mls-mpm3d-nim` v1.0.0 → v1.1.0 (cartograph create/bump → validate → checkin; never edit .cartograph/library)
- `proc resetGridStamps*[T](core: var MpmCore[T])`: zero-fills `nodeStamp` and sets `activeNodes.len = 0`. Doc: required after any external restore of `stepStamp`.
- `addParticleBox(..., snapCount = false)`: when true, per axis `n = round(r)` if |r − round(r)| ≤ 64·epsilon(T)·max(1, r), else `floor(r)`.
  - **Default stays false.** test_slice42 has about 20 `addMpmBox` call sites with calibrated tolerances, so a silent change of the default would move particle counts and mass across the fleet. Engine `addMpmBox` gets the same pass-through parameter. Flipping the default is **OQ-S65-5** (needs a full-suite measurement).
- Doc note: `projectAndComputeTau` is not idempotent for snow, sand and von Mises (Note 257 §3.1).
- Widget tests:
  - `resetGridStamps` makes a divergent in-place rollback bit-equal to a fresh core.
  - `snapCount` gives 12³ in both f32 and f64 for a 0.3 m box at 0.025 m spacing, at origins {0, 0.3, 0.4, 0.123}.
  - Default `snapCount = false` keeps the v1.0.0 counts (1331 f64 / 1584 f32 at origin 0.3/0.4).
- Then `cartograph install` the new version into `cg/` and keep the single live import in mls_mpm.nim (zero shadow copies).

## 6. OQ-S65-3 cheap fix (in scope as gate S65-10; system-local and deterministic)
- **`destroyBody(h)`:** before the arena swap-remove, for each granular system with planeOff = planes.len:
  - drop history entries whose wall index equals planeOff + dIdx;
  - rewrite entries for planeOff + lastIdx to planeOff + dIdx;
  - re-sort by key (insertion sort on the parallel arrays; usually 0–few changes).
- **`addGranularPlane` mid-simulation:** increment the wall index of every body-wall key, i.e. every wall index ≥ the old planes.len, by 1, then re-sort.
- The existing semantics are kept otherwise. The proper fix (stable slot keys) is noted, not done.

## 7. Test amendments (latent traps found this wake)
- `tests/test_slice61_snapshot_wave2.nim:560` and `tests/test_slice63_snapshot_wave3.nim:651` set bit 12 (`d[17] or 0x10`) as an "unknown bit".
- test_slice63:656 sets **bit 11** (`0x08`) with the comment "MPM still unknown".
- After wave 4 both bits are valid, and those checks would return `seBadChunkLayout` instead of `seBadFlags`.
- **Fix:** a shared helper `firstFreeMaskBit = ord(high(SnapshotSubsystem)) + 1` sets byte `16 + bit div 8`, mask `1 shl (bit mod 8)`. Keep the bit-31 probe.
- The test_slice63 bit-11 probe becomes "MPMS bit set without its chunk → seBadChunkLayout or seMissingChunk".
- test_slice57:309, test_slice61:566/629/676 and test_slice53:366 clear existing bits or set offset 16 = 1, and are unaffected.

## 8. Gates (new file `tests/test_slice65_snapshot_wave4.nim`, f64 + f32 each)
- **S65-1 Round trip:** each of the 4 MPM materials, GRAN, and mixed worlds: save → load → save is byte-identical, and `worldStateHash` is equal.
- **S65-2 End-to-end replay through `step()`:** a mixed world (floor, 2 dynamic boxes, MPM cylinder, 144+ grains touching a box, like the Note 258 scene) saved at step 25 replays 60 steps bit-exact against the uninterrupted run, (a) into a fresh world and (b) in place.
- **S65-3 Divergent in-place rollback:** after restore, add (+0.8, −1.5, 0) to MPM velocities and an impulse to a box. The result must equal a fresh-world load with the same perturbation. **Planted control:** `-d:nphyS65NoStampReset` (test-only, skips `resetGridStamps`) must diverge in at least one case. Note 258 found divergence for elastic and sand f64; the gate fixes those scenes.
- **S65-4 Plastic tau:** snow, sand and von Mises loaded into a fresh world replay bit-exact. **Control:** a test-only decode with `tauCount = 0` and `tauDirty = true` must diverge.
- **S65-5 Hash gap:** worlds that differ only in `particleTau[0].c0.x` (one ULP), or only in `stepStamp`, hash differently.
- **S65-6 GRAN cadence:** `granularStats` is identical between replay and reference after 60 steps. Decode leaves `neighborRebuilds` unchanged. The pair list after decode is bit-equal to the list at save time.
- **S65-7 Adversarial sweep:** grains {0 (empty system), 1, 64, 1000}; radius ratio {1, 3}; stiffnessScale {1e-4, 1e-2}; MPM particles {0, 1, ~4k}; save at steps {0, 1, 37}. All bit-exact round trips and 10-step replays. Cap the total wall time at about 60 s per precision; trim the grid if needed.
- **S65-8 Corruption fuzz:** for MPMS and GRAN, every truncation plus 512 seeded bit flips, then targeted mutations: matIdx out of range, an unsorted or duplicate history key, a wall index beyond planes + bodies, a NaN, an oversized grid, tauCount ≠ 0 and ≠ n, a count above its limit. Each must give a typed error, and the hash must be unchanged. Zero crashes.
- **S65-9 Coverage:** with MPM and GRAN active and no anonymous wind, `saveCheckpoint` succeeds without allowPartial and sfPartial is clear. Unknown-bit probes use `firstFreeMaskBit`. With an anonymous wind, the save still returns `seUnsupportedActiveSubsystem`.
- **S65-10 Topology-change history:** destroying the box a grain rests on removes exactly its spring entries; destroying another body remaps the moved body's keys, checked against a reference built by a brute-force key rewrite. `addGranularPlane` mid-simulation shifts body keys by 1. The history stays strictly sorted, and replay after the change is deterministic (two runs bit-equal).
- **Regression:** tests 53/57/61/63 green after the amendments; test_slice42 unchanged (the default count is untouched); full parallel `nimble test`; `nimble verify_pkg` (clean install + external import).

## 9. Deliverables and order for the build wake
1. Widget v1.1.0 (§5): create the bump, run its tests, `cartograph validate`, check in, install into `cg/`.
2. snapshot.nim: enum, ranks, limits, encoders and decoders, coverage.
3. mls_mpm.nim hash fix.
4. dem.nim / world.nim: the history fix (§6).
5. Test amendments (§7).
6. test_slice65.
7. `examples/snapshot_rollback_granular.nim`: MPM + DEM scene that saves, runs, rolls back, checks the hash and prints encode/decode µs.
8. Record encode and decode medians in the build note (Note 258 gives proxy baselines).
9. Full suite, then commit locally.

**Fallback if the wake runs short:** drop S65-10 and the §6 fix to the next hardening slice. Never drop S65-3 or S65-4.

## 10. Cartograph record
- Searched `.cartograph/library/universal/*` (no physics department; departments present: woodworking, modeling, modeling-sendcutsend-dfm-python).
- **Reused:** universal-binary-codec-nim v1.0.0, universal-fp-state-hash-nim, universal-gen-arena-nim, universal-spatial-hash3d-nim v1.1.0.
- **Upgraded:** universal-mls-mpm3d-nim → v1.1.0.
- **Not extracted:** the chunk codecs (engine-specific); the codec bulk-array put (OQ-S65-4) is deferred until it is measured to matter.
