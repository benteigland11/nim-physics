# Note 252 — Build Slice 63: NPHY v2 Snapshot Coverage Wave 3 (ARTI / EMAG / AERO + wind registry)

*Cycle 251 (Slot 3 — Build wake, Odd Hardening Track). Spec: Note 251. Built and verified 2026-12-28.*

## What was built
- `src/nim_physics/dynamics/snapshot.nim`: three new NPHY v2 chunks. They are **ARTI** (bit 8, rank 17), **EMAG** (bit 9, rank 18) and **AERO** (bit 10, rank 19). NumChunkRanks is 20 and the mask is 0x7FF. Each chunk has bounds checks. ARTI rebuilds articulations in a bit-exact order (initArticulation, then addLink, then finalize, then overwrite state). linkInertia and qTree are recomputed on decode.
- `articulation.nim`: `hashArticulation` now hashes tau, fExt and per-link config. This closes the Note 250 hash gap.
- `aerodynamics.nim` / `world.nim`: a private named wind registry. It provides `registerWind`, `setWindByName` and `clearWind`, and uses FNV-1a ids. Name collisions, empty names and unknown names raise. Re-registering a name rebinds the active wind. A stream whose wind name is not registered in the target world returns `seWindNotRegistered`, and the world and bytes are left unchanged. An anonymous `setWind` returns `seUnsupportedActiveSubsystem` in strict mode, or sets `sfPartial` with allowPartial.
- `electromagnetics.nim`: state accessors for the codec.
- Tests: new `tests/test_slice63_snapshot_wave3.nim` (18 OK, gates S63-1..8, f32 + f64). Earlier snapshot tests (slice53/57/61) were updated for the larger mask and the subsystems that are now covered. No checks were weakened or removed. Their expectations moved from "uncovered → error" to "covered → round trip".
- `examples/snapshot_rollback_ragdoll.nim`: a ragdoll chain with dipoles and a rotor under a registered gust.
- `benchmarks/bench_suite.nim`: added `snapshot_wave3_save_restore`.
- README snapshot section updated: 11 of 12 optional subsystems are now covered, and MPM is wave 4.

## Verification (measured this wake)
- `build/tools/run_tests --only:test_slice63_snapshot_wave3`: PASS, ok=18, 141.3 s.
- **Full parallel `nimble test`: 64 files, 945 OK, 0 failures, exit 0, wall 487.7 s.** The longest file was test_slice15 at 485.9 s. The baseline `tests/expected_ok.tsv` gained `test_slice63_snapshot_wave3 18`.
- Example `snapshot_rollback_ragdoll`: replay hash equal (0x977234E888118A03). Restoring without 'gust' gives seWindNotRegistered. Restoring with it registered gives seOk and an equal hash.
- f64 gate numbers (f32 matches in pass/fail):
  - S63-1 ARTI: 0 same-world and 0 cross-world (60-step) mismatches, ARTI chunk 5999 B. S63-1b: tau, fExt and stiffness each change the t0 hash.
  - S63-2 EMAG: 0/0 mismatches (chunk 1262 B). S63-3 AERO with registered wind: 0/0 mismatches (chunk 1325 B).
  - S63-4: registry errors are as listed above, and all of them hold.
  - S63-5 sweep: chain links 1/4/16/64 × dt 1/60 and 1/240, mass ratio 1/100/1e4, EM particles 0/1/1024, aero attachments 1/8/32. All have 0 mismatches. Fuzz (truncations + 512 bitflips per chunk): ARTI 497 accepted / 15 rejected, EMAG 473/39, AERO 483/29, and **bad=0** in every case. Inconsistent-state cases are rejected as specified.
  - S63-6: a rigid-only world still emits v1. A ROD1 stream into a wave-3 world resets the new subsystems with an equal hash. Bad flags and chunk/bit mismatches are rejected. A destroyed-articulation handle generation round-trips.
  - S63-7 mixed scene (rod, vehicle, ARTI, EMAG, AERO) through `step()`: 20 rollbacks over 600 steps with 0 mismatches. That holds both serial and under stepParallel T4, in both precisions.
  - S63-8 cost (f64 median, % of step):

    | Scene | Save | Restore |
    |---|---|---|
    | ARTI | 3.92% | 6.66% |
    | EMAG | 9.39% | 13.75% |
    | AERO | 0.64% | 0.91% |
    | Mixed | 1.76% | 2.69% |

    EMAG is high relative to a cheap 408 µs step. The allocation audit is skipped in the test build because nimAllocStats is not defined; `nimble bench_allocs` covers it.

## Cartograph
- Searched `.cartograph/library/` for snapshot, registry, codec, hash and checkpoint widgets. The candidates were `universal-binary-codec-nim` and `universal-fp-state-hash-nim`, which are already the basis of the NPHY codec and hash. No registry or checkpoint widget exists.
- **No extraction this slice**, as in the Note 251 decision. The wind registry has only one user (OQ-S63-4). The chunk codecs are engine-specific, and Slice 57 codec extraction failed its gate.

## New / carried open questions
- OQ-S63-1, OQ-S63-2 (MPM wave 4), OQ-S63-3 (NaN fExt IndexDefect) and OQ-S63-4 carry over.
- **OQ-S63-5:** the 64-link chain sweep uses collider-free links. Long collidable chains are untested for rollback parity.
- **OQ-S63-6:** EMAG restore costs 13.75% of a small EM step. A dirty-flag or in-place decode could cut it.
