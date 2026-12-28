# 244 — Build Slice 61: NPHY v2 Snapshot Coverage Wave 2 (ORBT / VEHI / FRAC)

**Cycle 243 · Slot 3 · Build Slice 61 · Odd Hardening Track.** Implements the frozen spec in Note 243.

## 1. What was built
- **snapshot.nim**
  - `SnapshotSubsystem` gains `ssOrbital` (bit 5 → `ORBT`, rank 14), `ssVehicle` (bit 6 → `VEHI`, rank 15) and `ssFracture` (bit 7 → `FRAC`, rank 16). `NumChunkRanks` is now 17.
  - `SubsystemMaskBits` is computed from `high(SnapshotSubsystem)`, which gives 0xFF. The stale "only bits 0..2" comment is replaced.
  - The v2 bit/chunk consistency loop in `walkChunks` now iterates over every `SnapshotSubsystem` instead of bits 0..4.
  - `coveredSubsystems` reports ORBT when `centrals/spacecraft/nbodyBodies` is non-empty, VEHI when `vehicles/soils` is non-empty, and FRAC when `enabled` or `bodies` is non-empty.
  - Those three are removed from `hasActiveOptionalSubsystem` and `activeOptionalSubsystems`. Articulations, MPM, EM and aero stay fail-loud.
  - 13 new `SnapshotLimits` fields with the Note 243 §1 defaults. Every count goes through `rdCount`.
- **ORBT:** encodes time, the n-body scalars, mode and quadrupole flag, then centrals, spacecraft (including the thruster) and n-body handles.
  - Validation: a central `body` must be Invalid or alive; spacecraft and n-body handles must be `snapAlive`.
  - Apply: swap, clear the scratch seqs, and reset `bhTree` to `initBarnesHutTree(16, 28)`.
- **VEHI:** encodes time, then per vehicle the chassis, wheelbase and controls, then wheels (config and state together), then axles, then soils.
  - Pacejka params are written in declaration order. The widget declares **36** floats (`fz0` … `cRoll`), not the 40 stated in Note 243 §2. All declared fields are written.
  - `groundDenseIdx` is not on the wire. Apply re-derives it from `groundBody` against the restored arena (T4).
  - The derived-but-hashed wheel outputs are written (T6).
  - Validation: chassis and soil bodies must be alive. `groundBody` may be Invalid or alive, or dead only when `inContact = false`. Axle indices must be in [0, nW).
- **FRAC:** encodes enabled, nextSeed, totalEvents, the brittle entries (desc + polyhedron vertices and faces) and `lastEvents` (T7).
  - Validation: face k < 3 gives `seInconsistentState`, and k > `maxFaceVerts` gives `seLimitExceeded`. Face indices must be in [0, nVert) (T2). Active entries need a live handle. Inactive entries and event handles only get the gen ≠ 0 sanity check, with `InvalidBodyHandle` allowed. Generation, cooldown and count fields must be ≥ 0.
  - Apply: swap, then reset `scratch`.
- **applySubsystems:** follows the Note 227 rule. A v2 stream with the bit set swaps the subsystem in. A v2 stream with the bit clear, or a v1 stream without sfPartial, resets it. A v1 stream with sfPartial leaves it untouched (T3). Decode stays all-or-nothing.
- **orbital.nim hash-gap fix:** `hashOrbitalSystem` now also hashes central `body.index/gen`, `atmoRefRadius/atmoRho0/atmoScaleHeight`, `thruster.scaleInertiaWithMass`, and every n-body member's index and gen. No golden orbital hash constants exist, and the slice52, slice53, slice55, slice57, slice58 and slice60 tests pass unchanged.

## 2. Tests
- New `tests/test_slice61_snapshot_wave2.nim`: 8 gates × f64/f32 = 16 [OK]. Baseline updated (`tests/expected_ok.tsv`: 16).
- **S61-1 parity** (K steps, save, N = 120 steps; restore into the same world and into a fresh `loadWorldBytes` world): 0 hash mismatches and 0 `fractureEvents` mismatches in every scene, and the immediate post-restore hash is equal.

| scene | snapshot bytes f64 / f32 | chunk payload f64 / f32 |
|---|---|---|
| vehicle (4-wheel car) | 3833 / 2097 | VEHI 2540 / 1312 |
| orbital (1 central, 1 spacecraft, 3 n-body) | 2928 / 1712 | ORBT 289 / 173 |
| fracture (after cascade, K=30) | 25378 / 16698 | FRAC 9335 / 6291 |
| combined VEHI+FRAC+MARN+PROP | 8249 / 4641 | VEHI 1356 (f32), FRAC 355 (f32) |

- **S61-2 sweep:** all cases pass in both precisions.
  - VEHI: mid-air drop from 0.5 m; touchdown edge at step 17; hard braking from 25 m/s with brake + handbrake (0 mismatches); soft soil (`drySandSoil`, max sinkage 0.1084 at step 31); two cars.
  - ORBT: mid-burn at 100% (K=0), at 50% (step 61) and at the final burn step (121; mdot raised to 2.0 so the burn ends); J2–J4; direct; Barnes–Hut; drag.
  - FRAC: before impact (step 5), impact step (first event at step index 6), during cooldown (cooldownRemaining 30, 13 entries), after a gen-2 cascade (falling glass slab from S46-7, first gen ≥ 2 event at step 25), and the anchored static wall (before and after fracture).
- **S61-3:** the combined mask is `{ssMarine, ssPropulsion, ssVehicle, ssFracture}`. Saving twice gives identical bytes, and save → load → save gives identical bytes.
- **S61-4 fuzz:**
  - Every stream truncation prefix is rejected (34405 in f64, 21665 in f32).
  - Every chunk-payload truncation of ORBT/VEHI/FRAC is rejected (14768 in f64, 9120 in f32).
  - These give `seInconsistentState`: face index out of range, face index −1, k = 2, negative generation, negative fragmentCount, axle index = nW, axle index −1, and stale chassis or spacecraft generations.
  - These give `seLimitExceeded`: k = 1000, nVert/nFace/nB over cap, nW/nV over cap, and nC = 65.
  - NaN gives `seNonFiniteValue`. A bad enum gives `seInvalidEnum`. A bad bool gives `seInvalidBool`. Mask bits 8 and 31 give `seBadFlags`.
  - A chunk without its bit, or a bit without its chunk, gives `seBadChunkLayout`. The chunk-without-bit cases use the combined scene so that the mask stays non-zero; with a single-bit stream, clearing the bit gives mask 0 → `seBadFlags`.
  - The destination world was unchanged after every rejection, and the valid streams still load afterwards.
- **S61-5:** at t0, replacing an n-body member, doubling `atmoRho0`, changing `central.body`, flipping `scaleInertiaWithMass` or changing `atmoScaleHeight` each changes `worldStateHash`. The unchanged copy keeps the same hash.
- **S61-6:** articulation, MPM, EM and aero scenes still return `seUnsupportedActiveSubsystem`. With `allowPartial` they set sfPartial and carry VEHI + FRAC (or ORBT).
- **S61-7:** rigid-only streams stay v1. A wave-1 MARN stream (bits 5–7 clear) loaded into a VEHI+ORBT+FRAC world resets the three new subsystems and matches the source hash. A v1 sfPartial stream keeps the vehicle system.
- **S61-8** (`-d:release -d:nimAllocStats --mm:arc`): 30 steps after a restore plus one warm step give `(allocCount: 0, deallocCount: 0)` for vehicle, orbital and fracture in both precisions.
  - Caveat 1: the audit primes the checkpoint with one extra restore first. The first restore from a fresh checkpoint stage swaps in the stage's empty buffers, so transient arrays such as contact end-events lose their capacity. A later contact-end event then allocates once. This is pre-existing Tier-1 behaviour, not specific to wave 2.
  - Caveat 2: the fracture audit saves at K = 90 instead of 30. At K = 30 a contact-end event inside the window allocates even with primed buffers.
  - **Cost vs step: the ≤ 10% target is NOT met** for these small scenes. Save/restore cost is roughly fixed per world, and the steps are only 3–21 µs:

| scene | bytes | step µs | save µs (% of step) | restore µs (% of step) |
|---|---|---|---|---|
| vehicle f64 | 3833 | 7.46 | 12.47 (167%) | 11.41 (153%) |
| orbital f64 | 2928 | 3.04 | 9.49 (312%) | 9.54 (314%) |
| fracture f64 (K=90) | 23908 | 20.84 | 71.10 (341%) | 62.02 (298%) |
| vehicle f32 | 2097 | 7.38 | 5.62 (76%) | 8.17 (111%) |
| orbital f32 | 1712 | 3.67 | 4.40 (120%) | 6.98 (190%) |
| fracture f32 (K=90) | 15892 | 21.44 | 57.98 (270%) | 73.40 (342%) |

  The spec allows reporting rather than asserting when timing is noisy, so S61-8 does not assert the ratio. The ratio is consistently above 10%, though, not just noisy.
- **Amendments:**
  - `test_slice53_snapshot_rollback.nim` S53-8: the vehicle, soil, n-body and fracture guard blocks are now covered blocks. Each checks that the name is gone from `activeOptionalSubsystems`, that save returns seOk with version 2, sfPartial clear and the right mask bit, and that saveCheckpoint works. The default-filled vehicle, soil and n-body entries make restore return `seInconsistentState` and leave the destination unchanged. The enabled-but-empty fracture system restores seOk with an equal hash. The MPM, EM, aero and articulation guards are kept. Still 18 [OK].
  - `test_slice57_snapshot_subsystems.nim` S57-3c: the unknown-bit case moves from bit 5 (`d2[16] = 32`) to bit 8 (`d2[17] = 1`), and a bit-31 case (`d3[19] = 0x80`) is added. Still 14 [OK].
- **Example:** `examples/snapshot_rollback_vehicle.nim`. A car at 12 m/s on dry sand hits a brittle wall. The checkpoint is saved at t = 0.33 s before impact (5834 B, v2, {ssVehicle, ssFracture}). After 4 s the run and the replay agree: hash `0xB1246BBB483E5BB9`, 6 fracture events, 12 fragments. `nimble examples` picks up every `examples/*.nim` automatically.
- **Benchmark:** `snapshot_wave2_save_restore` (vehicle on soil + orbit + fracture, after 60 steps), with a HASH MISMATCH check.
  - f64: 32634 B, save 101.4 µs, restore 81.8 µs.
  - f32: 20794 B, save 50.7 µs, restore 62.6 µs.
  - `nim c -r -d:release --mm:arc ... --validate-hashes` exited 0.

## 3. Gates run
- `nimble test` (parallel runner): `run_tests: wall 576.6 s, files 62, [OK] 914, failures 0`.
- `nimble examples`: exit 0, all 18 examples ran.
- `nimble verify_pkg`: ALL 3 MODES PASSED (local, git-URL, develop), git status unchanged.

## 4. Cartograph
Searched, reused, nothing new extracted. `universal-binary-codec-nim` (BinWriter/BinReader, chunk envelopes, CRC-32C, `readCount` caps) and `universal-gen-arena-nim` (`snapAlive` through the slot snapshot) are reused. The payload types come from `universal-vehicle-tire3d-nim` and `universal-convex-fracture3d-nim`. The nested seq-of-seq face pattern appears once, so the codec bulk-helper extraction stays deferred. No widget or `.cartograph/library` file was touched.

## 5. Open questions
- The ≤ 10% save/restore-vs-step target fails for the small wave-2 scenes (76–342% of step in release). Is the target meant relative to a fixed reference step, or should snapshot cost be reported in absolute µs?
- The first `restoreCheckpoint` from a fresh checkpoint stage drops transient buffer capacities (contact event lists, pair history). Should apply keep destination capacity instead of swapping?
- Wave 3: articulations, MPM, EM, and the aero wind callback registry.
