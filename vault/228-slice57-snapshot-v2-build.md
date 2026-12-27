# Note 228 — Cycle 227 (Slot 3, Build Slice 57, Odd Hardening Track): NPHY v2 Snapshot Coverage Wave 1 (ROD1 / MARN / MOOR) — BUILT

- **Date:** 2026-12-27
- **Cycle:** 227 (Slot 3 — Build wake). Implements Note 227 (spec freeze) on top of Notes 225 and 226.
- **Backlog:** Hardening #6 (snapshot coverage for optional subsystems), wave 1 done.

## What was built
- `src/nim_physics/dynamics/snapshot.nim`: NPHY v2. `SnapshotFormatVersion` stays 1 (base / rigid-only stream), plus new `SnapshotFormatVersionSubsystems = 2` and `SnapshotMaxFormatVersion = 2`, the `SnapshotSubsystem` enum {ssCosseratRods, ssMarine, ssMooring} (mask bits 0..2 at header offset 16), `coveredSubsystems(w)` and the `snapshotSubsystems(bytes)` header peek. New chunks ROD1 / MARN / MOOR at ranks 9–11. Restore is staged and all-or-nothing, and every embedded `BodyHandle` is validated (stale generation gives `seInconsistentState` and leaves the world untouched). Rigid-only worlds still write byte-identical v1 streams.
- Existing tests amended as Note 227 §0.2 listed: the S53 version and guard cases, the S54 marine guard flipped to a round-trip, and S56-12 renamed to "snapshot round-trip (Slice 57)".
- NEW `tests/test_slice57_snapshot_subsystems.nim` (S57-1..6 + S57-A).
- NEW `examples/snapshot_rollback_ocean.nim`. It is picked up by `nimble examples`, which globs `examples/*.nim`.
- `benchmarks/bench_suite.nim`: NEW `runSnapshotSubsystemBench` rows. README snapshot section updated.

## Verification (measured this wake)
- **Full `nimble test`:** 58 test files, 858 `[OK]`, 0 `[FAILED]`, nimble exit 0 (wall 3245 s; log `/tmp/nimble_test_s57.log`).
- **S57-1:** round-trip bit-exactness over scenes A (ocean: rods + marine + mooring) and B (rods only), with serial `step` and `stepParallel` T1/T4/T8. 16 configurations per precision, all hashes equal.
- **S57-2:** 10 rollback cycles give the same final hash as a straight run (f64 63BA47B6EE1A976C, f32 97D4E014473A1B3F). The allocation audit is skipped in the plain test build because `nimAllocStats` is not defined.
- **S57-3:** v1 byte identity for the rigid pyramid (f64 25,057 B, crc32c 0x4C4C0294). Mask/chunk mismatches and a v1 stream carrying ROD1 give `seBadChunkLayout`. Legacy v1 `sfPartial` keeps the subsystems, and v1 non-partial resets them (Trap T3).
- **S57-4:** adversarial corruption. In f64 every truncation of ROD1 (9,000 B), MARN (3,184 B) and MOOR (11,702 B) is rejected. Bit-flips are either rejected with a typed error or accepted, and accepted worlds stepped 10x without crashing.
- **S57-5:** a stale generation in ROD1 / MARN / MOOR gives `seInconsistentState` and leaves the world untouched.
- **S57-6:** with articulations also active, the partial v2 stream (f64 24,643 B) has the full mask, `sfPartial` set, and `activeOptional = ["articulations"]`.
- **S57-A:** adversarial sweep. f32: 20 cases in 34.0 s; f64: 22 cases in 61.6 s. All immediate and +60-step hashes are equal. This is a **reduced grid**, not the full N x rod x Hs x snapStep product: the test restricts heavy cases (N = 256 or 512-node rods) to f64 and limits Hs / snapStep in debug builds under the §6 wall-time control.
- **Example:** checkpoint at t = 2.0 s: 24,643 B, version 2, all 3 subsystems. Run 1 and the rewound run 2 at t = 3.0 s match exactly (hash 0x1FF0B103CFBF87E3, same buoy position and fairlead tensions).
- **`nimble verify_pkg`:** all 3 modes passed (local, git-URL, develop), and the external consumer reports snapshot_bytes = 2151.

## Benchmarks (`nimble bench`, -d:release --mm:arc, T = 1, median)
| scene | prec | bytes | step µs | save µs (% step) | restore µs (% step) |
|---|---|---|---|---|---|
| ocean (A) | f32 | 12,587 | 5,557 | 28.9 (0.52%) | 35.3 (0.64%) |
| ocean (A) | f64 | 24,643 | 5,953 | 73.9 (1.24%) | 60.2 (1.01%) |
| rod 1000 nodes | f32 | 132,192 | 134,494 | 281.9 (0.21%) | 303.7 (0.23%) |
| rod 1000 nodes | f64 | 264,208 | 77,765 | 609.7 (0.78%) | 541.4 (0.70%) |

**Codec gate (Note 227 §7):** the 1,000-node rod encode and decode are both under 1% of one `step()`, far below the 10% gate. So `universal-binary-codec-nim` v1.1.0 (bulk float helpers) was **not extracted (below gate)**.

## Cartograph
- Searched `.cartograph/library/` for codec, snapshot, binary and serial widgets. Found only `universal-binary-codec-nim` (v1.0.0), which is already installed in `cg/` and imported by `snapshot.nim` (`cg/universal_binary_codec_nim/src/binary_codec_lib`). Reused it, and created no new widget this slice: the gate failed, and the chunk codecs are engine-specific.

## New open questions
- The 1,000-node rod `step()` is slower in f32 (134 ms) than in f64 (78 ms), with high variance (σ ≈ 36 ms vs 21 ms). Investigate a possible f32 convergence or iteration-count effect, or denormals, in the rod solver.
- Snapshot wave 2: articulations, MPM, EM, vehicles, orbital, fracture. `aeroSystem.wind` still needs a callback registry.
- Run S57-2's allocation audit under `-d:nimAllocStats` (bench_allocs) for the subsystem scenes.
