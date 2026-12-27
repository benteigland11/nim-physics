# Note 227 — Cycle 226 (Slot 2, Build Slice 57 Pre-Flight Spec Freeze): NPHY v2 Snapshot Coverage Wave 1 (ROD1 / MARN / MOOR)

- **Date:** 2026-12-27
- **Cycle:** 226 (Slot 2 — Odd Hardening track -> Build Slice 57 at Cycle 227)
- **Prior:** Note 225 (research), Note 226 (poison probe and Option A)
- **Status:** FROZEN. The build wake implements exactly this.

---

## 0. Slot 2 checks resolved this wake (code audit)

1. **Rod Lagrange multipliers are never warm-started, in any solve mode.**
   - `world.nim:3909–3911` zeroes `core.lambdaV[e]` / `lambdaU[e]` right after `predictRodNodes` on every substep.
   - The widget's `stepRodCoreSubstep` does the same.
   - `RodSolveMode` is {`rsmBlock3x3`, `rsmScalarGS`}, and both go through that path.
   - So `lambdaV/U`, `prevPos` and `prevRot` are not serialized. This confirms Note 226 for all modes.
2. **S53 tests that hard-code v1 or guard behaviour** (`tests/test_slice53_snapshot_rollback.nim`). These must be amended and documented:
   - L104 `data[4] == 1` and L110 `SnapshotFormatVersion == 1`: **unchanged**. Rigid-only worlds still write v1, and the `SnapshotFormatVersion` constant stays 1, meaning the base version (see §1).
   - L356 `d[4] = 2` expects `seUnsupportedVersion`: **amend** to `d[4] = 3`, and add a new case: v2 header with `subsystemMask = 0` gives `seBadFlags`.
   - L362 `d[16] = 1` on a v1 stream expects `seBadFlags`: **unchanged**, because the v1 reserved field must still be 0.
   - S53-8 `checkGuard(w, "cosseratRods")`: **move** to a new "covered" block (save succeeds without `allowPartial`, `sfPartial` clear, round-trips). The other 7 guard blocks stay.
   - `tests/test_slice54_marine_hydro.nim:342–345` and `tests/test_slice56_mooring_cables.nim:714–722` (S56-12): **flip** to "save without `allowPartial` gives `seOk` and round-trips". Rename S56-12 to "snapshot round-trip (Slice 57)".
3. **Restore commit point:** `applyStage` (`snapshot.nim:1295`) swaps every stage buffer into the world, so rollback loops reuse capacity. The new subsystems follow the same swap pattern, which keeps the S53-9 zero steady-state allocation property.

## 1. Header and format (`src/nim_physics/dynamics/snapshot.nim`)

```nim
const
  SnapshotFormatVersion* = 1'u16            # unchanged: base / rigid-only stream version
  SnapshotFormatVersionSubsystems* = 2'u16  # NEW: stream carries subsystem chunks
  SnapshotMaxFormatVersion* = 2'u16         # NEW
type
  SnapshotSubsystem* = enum                 # NEW (bit order is the wire format)
    ssCosseratRods   ## bit 0 -> ROD1
    ssMarine         ## bit 1 -> MARN
    ssMooring        ## bit 2 -> MOOR
  SnapshotSubsystems* = set[SnapshotSubsystem]
func snapshotSubsystems*(data: openArray[byte]): SnapshotSubsystems  # NEW: header peek, {} when v1 or invalid
```

- Header offset 4 (u16 version): accepts 1 or 2, otherwise `seUnsupportedVersion`.
- Offset 16 (u32): **v1 must be 0** (otherwise `seBadFlags`). **v2 is `subsystemMask`**: it must be non-zero, and only bits 0–2 are allowed, otherwise `seBadFlags`.
- **Encoder:** compute `mask` from the active covered subsystems (`cosseratRods.len > 0`, `marineSystem.isActive()`, `mooringSystem.isActive()`). If `mask == {}`, write exactly the Slice 53 v1 bytes (byte identity, so the S53 golden checks stay valid). Otherwise write version 2 with the mask, and emit the chunks in rank order.
- **Chunk ranks:** `tagRank` gets ROD1 = 9, MARN = 10, MOOR = 11, and `walkChunks` moves to `array[12, ChunkSpan]`. Rules:
  - v1 stream containing any rank 9–11 chunk: `seBadChunkLayout`.
  - v2 stream where bit i is set and chunk 9 + i is missing, or chunk 9 + i is present and bit i is clear: `seBadChunkLayout`.
  - Unknown tags are still skipped, unchanged.
- **Static-geometry flag rule:** unchanged. Subsystem chunks don't depend on `sfStaticGeometry`.

## 2. Coverage predicates

- `hasActiveOptionalSubsystem` and `activeOptionalSubsystems` **drop** `cosseratRods`, `marineSystem` and `mooringSystem`. Seven uncovered subsystems remain: articulations, mpmSystems, emSystem, aeroSystem, vehicleSystem, orbitalSystem, fractureSystem.
- NEW `func coveredSubsystems*[T](w: PhysicsWorld[T]): SnapshotSubsystems`: what the next save will include.
- With `allowPartial = true` and an uncovered subsystem active, the covered subsystems are **still serialized** and `sfPartial` is set.

## 3. Restore semantics (all-or-nothing, staged)

- `SnapshotStage[T]` gets `rods: seq[CosseratRod3D[T]]`, `marine: MarineSystem[T]`, `mooring: MooringSystem[T]` and `subsystems: SnapshotSubsystems`. They are decoded into the stage. On any error the world is untouched.
- `applyStage` decides per covered subsystem:
  - **v2 stream with the bit set:** swap the stage value in.
  - **v2 stream with the bit clear, or a v1 stream *without* `sfPartial`:** reset (`cosseratRods.setLen(0)`, `marineSystem = initMarineSystem[T]()`, `mooringSystem = initMooringSystem[T]()`). That snapshot was taken with the subsystem inactive, so this is correct rollback.
  - **v1 stream *with* `sfPartial`** (legacy partial snapshots from Slices 53–56): **leave the world's subsystem untouched**, matching the old behaviour. Documented as **Trap T3**.
- After the swap:
  - Mooring: rebuild derived arrays by sizing `prevPos, tangent, invMPar, invMPerp, fluidU, fluidDuDt, fluidEta` to `nSegments + 1` (zeros or default), `lambdaEndA/B = 0`, `compressiveCount = 0`, `useFluidSamples = false`, `bodyIndex = -1`.
  - Rods: `prevPos = pos`, `prevRot = rot`, `lambdaV/U = 0`, sized to `nElems`.
  - Marine: `scratch = default`, re-initialised in place (no allocation; the fixed arrays are already there).
  - This rebuild uses `setLen` on the stage-recycled seqs, so steady-state rollback has zero allocations.

## 4. Chunk payloads (all scalars through `putFloat` / `rdScalar`, so `T`-width and finiteness are checked as in v1)

### 4.1 `ROD1`
`u32 nRods`, then for each rod:
- `i32 nNodes, i32 nElems, bool closed, T radius, u8 solveMode, i32 iterations, bool selfCollision, T friction, T damping`
- Per node (`nNodes`): `pos(3) vel(3) rot(4) angVel(3) invMass(1) invInertia(3) extForce(3) extTorque(3)`
- Per element (`nElems`): `restLen(1) restCurv(3) kv(3) ku(3)`
- `u32 nPlanes`, then `normal(3) offset(1)` each
- `u32 nAtt`, then `u8 kind, i32 nodeIdx, BodyHandle body, localAnchor(3), localRotOffset(4), T compliance, bool collideAttached` each

Checks:
- `nNodes >= 0`
- `nElems == (if closed: nNodes else: max(0, nNodes - 1))` (Slot 3 must confirm this against `initRodCore` L443–447, and use the widget's own rule if it differs), otherwise `seInconsistentState`
- `0 <= nodeIdx < nNodes`
- enums in range, otherwise `seInvalidEnum`
- every attachment `body` alive under `snapAlive`, otherwise `seInconsistentState`

### 4.2 `MARN`
`env`: `waterY, rho, g, depth`, then `i32 nWaves` (`0..MaxWaveComps = 64`), then `nWaves x (amp, omega, k, phase, dirX, dirZ)`, then `T time`, then `u32 nBodies`. For each body:
- `BodyHandle body`, `bool active`
- `u32 nParts`. For each part: `u8 kind, localPos(3), localRot(4), radius, totalVolume`, then the hull: `u16 nv, nf, ni` (`nv <= MaxHullVerts = 256`, `nf <= MaxHullFaces = 512`, `ni <= MaxFaceIndices = 2048`, otherwise `seLimitExceeded`), `nv x vert(3)`, `nf x (u16 faceOff, u8 faceLen)`, `ni x u16 index`. Each face must satisfy `faceOff + faceLen <= ni` and every index must be `< nv`, otherwise `seInconsistentState`.
- `addedMass` (36), `bool hasAddedMass, useKirchhoffCoriolis, useFroudeKrylov, useLongWaveDiffraction`, `morison(cdLin, cdQuad, cdAng, areaRef, lengthRef)`
- For each dof 0..5: `u8 pronyCount` (`<= MaxPronyTerms = 8`), then `count x (alpha, beta, c, s)`, then `count x (zr, zi)`
- `wakeTol`, `lastSubmergedVol`, `lastBuoyancyForce(3)`, `lastHydroTorque(3)`, `lastRadiationForce(3)`
- The body handle must be alive.
- Unused fixed-array tails are zero-filled on decode, so decoding is deterministic regardless of stage history.

### 4.3 `MOOR`
- **System:** `env`: `waterY, rho, g, seabedY, bool seabedEnabled, current(3)`. Then `T time, bool useMarineEnv, T lastSampleTime, i64 substepCount` (written as u64), then `u32 nLines`.
- **Per line:**
  - `lineType`: `diameter, massPerLen, volumePerLen, ea, dampingBA, cdNormal, cdAxial, caNormal, caAxial, seabedMuAxial, seabedMuTransverse, u8 addedMassMode`
  - `i32 nSegments` (`>= 1`), `unstretchedLength, l0` (`l0 > 0`), `origin(3)`, `i32 iterations` (`>= 1`), `bool active, fixedA, fixedB`, `velDamping`
  - `endA` and `endB`, each `u8 kind, localAnchor(3), target(3), tension(3)`
  - `BodyHandle endBodyA, endBodyB` (the `endBodies` tuple)
  - Per node (`nSegments + 1`): `pos(3) vel(3) mass extraMass extraVol extForce(3)`
  - Per segment: `tensionLambda`
- **Checks:** the handle must be alive for each `meBody` end. Handles on non-body ends are stored verbatim and not validated, because the world path never reads them.
- **Cross-chunk check:** after both are staged, if `mooring.useMarineEnv` and the MARN bit is clear, that is fine (mooring then uses its own clock). No error.

### 4.4 Limits (`SnapshotLimits` gets new fields, with defaults in `defaultSnapshotLimits`)
`maxRods = 1_048_576`, `maxRodNodes = 67_108_864` (total across rods), `maxMarineBodies = 1_048_576`, `maxHullParts = 1_048_576`, `maxMoorLines = 1_048_576`, `maxMoorNodes = 67_108_864` (total). Every count goes through `rdCount(sr, d, limit, minRecordBytes)`, with `minRecordBytes` equal to the smallest record size for that `T`. That gives early truncation rejection and makes oversize counts fail loudly instead of trying to allocate.

## 5. Traps for the build wake

- **T1:** never serialize `MarineScratch` (it holds about 30 KB of fixed arrays) and never compare it in tests. The hash excludes it.
- **T2:** the `HullMesh` fixed arrays are large. Decode must not build a temporary `HullMesh` on the stack inside a loop at high f64 sizes. Write in place: `stage.marine.bodies[i].parts[j].hull.verts[k] = ...`.
- **T3:** legacy v1 `sfPartial` streams leave subsystems untouched (§3). Test it explicitly.
- **T4:** `substepCount` is an `int`. Write it as u64 and reject values above `high(int)` on 32-bit platforms (`seLimitExceeded`).
- **T5:** `worldStateHash` must equal the original **immediately after restore**. That's why hashed outputs (`tensionLambda`, end tensions, `last*`, `time`) are serialized.
- **T6:** `stepParallel` with rods or moorings active already falls back from island-parallel (`hasActivePostSolveSubsystems`). The S57 determinism gates compare S, T1, T4 and T8 after a restore, not across island modes.

## 6. Frozen test plan — `tests/test_slice57_snapshot_subsystems.nim` (generic over `T`, float64 and float32)

Scenes, built so every serialized state field is actually exercised (a lesson from Note 226):
- **(A) Ocean scene:** JONSWAP sea, an 8,000 kg buoy **with a heave Prony term** and added mass, 4 lines x 24 segments with seabed contact, a 0.6 m/s current, plus a 16-segment Cosserat rod **welded to the buoy** (`rakWeld`) and a clamped rod.
- **(B) Rod-only scene:** `rsmScalarGS`, a closed ring rod, plus a ground plane.
- **(C) Rigid-only Slice 53 pyramid:** for v1 byte identity.

Gates:
- **S57-1 Round-trip bit-exactness:** for scenes (A) and (B), save at step 60 and at step 137, restore into a **fresh `initWorld`** and also into the **same world after 50 extra steps** (rollback). Then: hash equals immediately after restore (T5), and after stepping 240 more the hash equals an uninterrupted run. Cover `step()` and `stepParallel` T1, T4 and T8. Tier 1 (`saveCheckpoint` / `restoreCheckpoint`) and Tier 2 (bytes) must both pass.
- **S57-2 Rollback loop and allocations:** 10 cycles of checkpoint, 30 steps, restore, 30 steps on scene (A). The final hash equals a straight run. After a warm-up cycle, an `allocs` audit over 5 cycles shows **0 allocations** (same method as S53-9).
- **S57-3 Compatibility:**
  - (a) Scene (C) bytes are **identical** before and after Slice 57 (compare against the hash of the bytes a fresh Slice 53 build would produce: the build wake records the current `crc32c` of scene (C)'s stream **before** editing `snapshot.nim` and asserts it after).
  - (b) Version 3 gives `seUnsupportedVersion`.
  - (c) v2 with mask 0, or mask bit 3, gives `seBadFlags`.
  - (d) Mask bit set without its chunk, or chunk without its bit, or a v1 stream with a ROD1 chunk: `seBadChunkLayout` (CRC re-patched).
  - (e) **Trap T3:** a legacy v1 `sfPartial` stream restored into a world with moorings leaves the moorings untouched. A v1 non-partial stream resets them.
  - (f) `snapshotSubsystems(bytes)` reports the mask.
- **S57-4 Adversarial corruption sweep:** for each of ROD1, MARN and MOOR in scene (A), truncate at every byte offset inside the chunk, and bit-flip every byte with the CRC re-patched. Each case returns an error **or** `seOk`. If `seOk` (a flip in a float mantissa can still be valid), the restored world must step 10 times without crashing. On error, the destination world's hash is unchanged. There must be zero crashes or panics.
- **S57-5 Handle validation:** destroy the buoy after saving and restore into a world whose slot table differs. Hand-craft three streams with stale generations for the rod attachment, the marine body and the mooring `meBody` end. Each gives `seInconsistentState`, and the world is untouched.
- **S57-6 Honest coverage and partial:**
  - `coveredSubsystems` matches the scene.
  - With articulations also active: save without `allowPartial` gives `seUnsupportedActiveSubsystem`; `activeOptionalSubsystems` lists only `"articulations"`.
  - `allowPartial = true` gives a v2 stream with `sfPartial` and the ROD1, MARN and MOOR chunks present.
- **S57-A Adversarial parameter sweep** (scene A variants): mooring segments N ∈ {1, 8, 64, 256} x rod nodes ∈ {2, 32, 512} x wave steepness ∈ {0 (no waves), Hs 0.5, Hs 2.0} x snapshot step ∈ {1, 17, 240}, in both precisions. Each case: immediate hash equality and hash equality after 60 steps. Wall-time control: run the N = 256 / 512-node cases in f64 only if total time exceeds 120 s, and record the reduced grid honestly.
- **Existing-test amendments:** exactly the list in §0.2.

## 7. User-facing additions

- `examples/snapshot_rollback_ocean.nim` (NEW): scene (A). Run 2 s, checkpoint, run 1 s, rewind, re-simulate. Print the buoy position, fairlead tensions and hashes, showing equality, plus the snapshot byte size and the subsystem mask. Add it to `nimble examples`.
- `benchmarks/bench_suite.nim`: NEW row `runSnapshotSubsystemBench` measuring encode and decode µs and bytes for scene (A) and a 1,000-node rod, plus `step()` µs for the same scenes. **Codec bulk-helper gate:** if 1,000-node rod encode or decode is more than 10% of one `step()`, extract `universal-binary-codec-nim` v1.1.0 (`putFloatArray` / `getFloatArray`) through `cartograph create` / `validate` / `checkin`. Otherwise record "not extracted, below gate" with the numbers.
- README snapshot section: list the covered subsystems and the v2 compatibility rule.
- `nimble verify_pkg` (clean install plus external import) must stay green.

## 8. Cartograph plan for the build

- Re-search `.cartograph/library/` before editing (codec, serial, snapshot, state, recorder).
- Reuse `universal-binary-codec-nim` v1.0.0 (`BinWriter`, `beginChunk`/`endChunk`, `crc32c`, `readCount`) and `universal-fp-state-hash-nim` (via `worldStateHash`).
- Subsystem widgets stay plain data. No widget source changes are expected, so the Gate 4 ledger stays at 48/48 unless the codec v1.1.0 gate fires.
