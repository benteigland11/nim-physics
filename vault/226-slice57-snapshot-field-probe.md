# Note 226 — Cycle 225 (Slot 1, Build Slice 57 Research): Snapshot Coverage Wave 1 — Poison-Probe Field Classification & Format Decision

- **Date:** 2026-12-27
- **Cycle:** 225 (Slot 1 — Odd Hardening track -> Build Slice 57)
- **Prior:** Note 225 (Slot 0 research and proposal)
- **Prototype:** `vault/prototypes/slice57_snapshot_field_probe.nim` (ephemeral; nothing in `src/` changed)

---

## 1. Method (read-before-write poison probe)

Scene: the Slice 56 spread-moored buoy:
- directional JONSWAP sea (Hs 1.0 m, Tp 6.5 s, 12 x 4 components)
- 8,000 kg box buoy with added mass and Froude–Krylov forces
- 4 lines x 24 segments, with seabed and a 0.6 m/s current
- plus a clamped 16-segment Cosserat rod

Settings: `substeps = 4`, `dt = 1/60`, serial `step()`.

Procedure:
1. Step 60 times.
2. Copy the world (`var b = a`, a value copy).
3. Poison one field group in the copy (NaN, a sentinel, or default).
4. Step both worlds 120 more times through the real `step()` API.
5. Compare `worldStateHash`.

An identical hash after 120 steps means the field is overwritten before it is read: it is derived and does not need serializing for dynamics. A diverged hash means it is state. Every case was run in **float64 and float32**. Positive controls were included so the probe can be shown to detect state.

Build: `nim c -r -d:release --path:src`. The run took 1 m 27 s wall time. A second run with `-d:withProny` attaches a heave Prony radiation term (`alpha 0.9, beta 1.6, c 1400, s 300`).

## 2. Measured results (identical in f64 and f32)

| Field group | Poison | Result |
|---|---|---|
| CONTROL mooring `vel` | +1e-3 | **STATE** (diverged) ✔ |
| CONTROL rod `vel` | +1e-3 | **STATE** ✔ |
| rod `angVel` | +1e-3 | **STATE** ✔ |
| CONTROL marine `pronyStates.zr` | +1 | **identical without Prony terms**; **STATE with `-d:withProny`** ✔ |
| mooring `tangent` | NaN | derived |
| mooring `prevPos` | NaN | derived |
| mooring `invMPar/invMPerp` | NaN | derived |
| mooring `fluidU/fluidDuDt/fluidEta` | NaN | derived |
| mooring `tensionLambda`, `lambdaEndA/B` | NaN | derived (reset to 0 in `predictMoorNodes` every substep, with no cross-step warm start) |
| mooring `endA/endB.tension` | NaN | derived (recomputed in `finishMooringEndTensions`) |
| mooring body-end `endB.target` | NaN | derived (`refreshMooringBodyEnds` each substep) |
| mooring `compressiveCount`, `substepCount`, `lastSampleTime` | sentinel / NaN | derived (counters and diagnostics) |
| mooring `MoorEnd.bodyIndex` | -7 | derived. **The world path never reads it**: ends resolve through `endBodies` -> `arena.denseIndex(handle)` every substep. Probe 2 from Note 225 is closed with no caching hazard. |
| marine `scratch` | default | derived |
| marine `last*` telemetry | NaN | derived |
| rod `prevPos/prevRot` | NaN | derived |
| rod `lambdaV/lambdaU` | NaN | derived (no cross-step warm start in this rod configuration) |

All runs with `-d:withProny` also left every non-control case identical, with no surprises.

**Lesson about the probe itself:** the first Prony control was invalid, because the buoy had no Prony terms (`pronyCounts = 0`), so `pronyStates` was never read. The S57 tests must use scenes that actually exercise each state field: Prony terms attached, seabed contact, waves on, and a body-attached rod.

## 3. Serialization decision per field

There are two goals:
- (a) **bit-exact dynamics** after restore
- (b) **`worldStateHash(restored) == worldStateHash(original)` immediately after restore**, with user queries (`mooringFairleadTension`, `mooringSegmentTension`, marine telemetry) returning the same values right away

Goal (b) needs the *hashed or queryable outputs* even though they are dynamically derived.

- **MOOR chunk:**
  - **Environment:** `env` (`waterY, rho, g, seabedY, seabedEnabled, current`), `time`, `useMarineEnv`, `lastSampleTime`, `substepCount`.
  - **Per line, configuration:** `lineType` (10 scalars + `addedMassMode`), `nSegments`, `unstretchedLength`, `l0`, `origin`, `mass[]`, `extraMass[]`, `extraVol[]`, `extForce[]`, `velDamping`, `iterations`, `active`, `fixedA/B`, and `endA/endB` (`kind`, `localAnchor`, `target`; the target matters for fixed ends).
  - **Per line, state:** `pos[]`, `vel[]`.
  - **Per line, hashed outputs:** `tensionLambda[]`, `endA/B.tension`.
  - Plus `endBodies[]` handles.
  - **Skipped and rebuilt** (sized by `nSegments`, values zero or default): `prevPos, tangent, invMPar, invMPerp, fluidU, fluidDuDt, fluidEta, lambdaEndA/B, compressiveCount, useFluidSamples`.
  - `bodyIndex` is written as -1 and documented as unused.
- **MARN chunk:**
  - **Environment:** `env` (`waterY, rho, g, depth, nWaves`, then only the first `nWaves` of `waves[MaxWaveComps = 64]`), `time`.
  - **Per body:** `body` handle, `active`, `parts[]` (kind, `localPos`, `localRot`, `radius`, `totalVolume`, and the HullMesh written **compactly**: `nv/nf/ni`, then only the used `verts/faceOff/faceLen/indices`; decode zero-fills the rest of the fixed arrays `MaxHullVerts = 256`), `addedMass` (36 scalars), the three flags, `morison` (5), `pronyCounts[6]`, only the used `pronyTerms`, **`pronyStates` (only the used `zr/zi` entries; integrated state)**, `wakeTol`, and `last*` (hashed).
  - `scratch` is skipped.
- **ROD1 chunk:**
  - **Per rod, configuration:** `nNodes, nElems, closed, radius, solveMode, iterations, selfCollision, friction, damping, invMass[], invInertia[], restLen[], restCurv[], kv[], ku[], planes[], extForce[], extTorque[]`.
  - **Per rod, state:** `pos[], vel[], rot[], angVel[]`.
  - **Attachments:** `kind, nodeIdx, body, localAnchor, localRotOffset, compliance, collideAttached`.
  - **Skipped:** `prevPos, prevRot, lambdaV, lambdaU`, which are rebuilt as copies of `pos/rot` and zeros.
  - **Slot 2 check:** confirm that `lambdaV/U` are not warm-started in *any* `RodSolveMode`. The probe covered only the default mode. If any mode warm-starts, serialize them.

## 4. Format decision: **Option A** (frozen direction)

`SnapshotFormatVersion` becomes 2, and the old reserved u32 at offset 16 becomes a `subsystemMask` (bit 0 ROD1, bit 1 MARN, bit 2 MOOR; other bits give `seBadFlags`). The decoder accepts v1 (mask must be 0, no subsystem chunks) and v2. A set bit without its chunk, or a chunk without its bit, gives `seBadChunkLayout`. A v1-only decoder sees `seUnsupportedVersion`, which is loud and accurate.

Option B (reuse the reserved field while staying at v1) is rejected: the error would be a misleading `seBadFlags`, and the probe found no need for v1 byte identity, because the S53 tests compare hashes and restore round-trips, not golden bytes. **Slot 2 must grep `tests/test_slice53*` for hard-coded version or header bytes to confirm this.**

Encoder rule: write a v2 header only when at least one covered subsystem is active. Otherwise write exactly v1, so rigid-only snapshots stay byte-identical to Slice 53 output.

## 5. Size estimates (computed from the field lists above, not measured)

- **MOOR, Slice 56 bench scene** (4 lines x 32 segments, 33 nodes): per line, about 33 x (pos 3 + vel 3 + mass/extraMass/extraVol 3 + extForce 3) + 32 tensions + about 40 header scalars ≈ 468 scalars. The scene totals about 1,870 scalars: ≈ 15 KB in f64 or 7.5 KB in f32.
- **ROD1, 1,000-node rod:** state is 13 scalars per node and configuration is about 25 per node, ≈ 38k scalars: ≈ 300 KB in f64.
- **MARN, one box buoy:** under 1 KB plus waves (nWaves x 6 scalars; the example's 48 waves come to 2.3 KB in f64).
- **Codec v1.1.0 bulk helpers:** the per-element `putFloat` is inline and appends to a seq. Whether bulk `putFloatArray` / `getFloatArray` (one `setLen` + a little-endian copy, with an optional finiteness check) is worth extracting gets decided in the Slot 3 benchmark row. The threshold is if encode or decode of the 1,000-node rod costs more than 10% of one `step()` of that scene. Until then, **no extraction**, recorded honestly.

## 6. Open items for Slot 2 (spec freeze)

1. Check `lambdaV/U` warm-starting across all `RodSolveMode` values.
2. Grep the S53 tests for v1 header constants.
3. Exact `SnapshotLimits` additions and defaults.
4. Exact decode-stage struct fields (`SnapshotStage[T]` gets `rods`, `marine`, `mooring`, and `subsystemMask`).
5. Full-replace semantics when the mask bit is absent (reset to `initMarineSystem` / `initMooringSystem` / an empty `cosseratRods`).
6. Handle validation through `snapAlive` for rod attachments, marine bodies and mooring `endBodies` (`meBody` ends only).
7. Freeze S57-1..6 + S57-A, with exercised-state scenes (Prony on, body-attached rod, seabed contact).
8. An `examples/` checkpoint/rollback demo and a benchmark row.

## 7. Cartograph

No new search hits since Note 225. The library still has no snapshot or state-recorder widget. Reuse: `universal-binary-codec-nim` v1.0.0 and `universal-fp-state-hash-nim` (through `worldStateHash`). The codec v1.1.0 bulk-helper extraction is deferred until the benchmark gate in §5.
