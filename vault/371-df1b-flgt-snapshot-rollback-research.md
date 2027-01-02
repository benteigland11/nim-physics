# 371 — DF-1b research: FLGT snapshots, rollback, and bit-exact continuation

**Cycle 361 (Slot 1), Jan 1, 2027.** Research for Build Slice 91 (Cycle 363). Base commit `6f486d6c2f1b601cc01b9b7394eb1a4733974634`. No engine code changed. No full test suite, benchmark, or heavy job was run.

Labels: **[V]** checked this cycle against repository source or a fetched external source; **[C]** computed by `/workspace/df1b-cycle361/probe.nim` (output in `probe.out`); **[P]** proposed design; **[U]** unverified.

## 1. Question and summary

**Question:** Which flight and world values must an FLGT snapshot preserve so that a restored world, including its event recorder, continues bit for bit, and how should this fit the existing NPHY snapshot codec?

OQ-DF-28 was selected because preserving only FLGT fields would leave the rigid bodies, which flight reads, subject to the existing codec. Note 370 already specifies most of the event taxonomy and thresholds.

Recommendations for the Cycle 362 freeze:
1. In any NPHY v2 snapshot containing FLGT, preserve the exact bits of every finite floating-point field, including rigid bodies and other subsystems. Keep canonical bytes for snapshots without FLGT.
2. Save all active aircraft records and three persistent parts of `FlightScratch`: `started`, `controllerFlags`, and `entry`.
3. Keep recorder history outside the world snapshot. Store a small cursor and restore history from a matching prefix or a separate continuation bundle.
4. Keep `worldStateHash` unchanged and add a separate exact continuation hash.

The note 370 scope remains: export and events first, then FLGT snapshots and rollback. DF-2 follows.

## 2. Current engine and codec [V]

Paths below are relative to `src/nim_physics/`.

- `dynamics/snapshot.nim` writes NPHY v1 for base worlds and v2 when optional subsystems are present. Its 24-byte header contains precision, flags, and a u32 subsystem mask; CRC-32C covers the stream. The last subsystem is `ssFlex`, bit 22, rank 31. `NumChunkRanks` is 32. `walkChunks` requires each subsystem's rank to equal `9 + ord(subsystem)` and requires header bits and chunks to agree.
- Flight saves are refused in three places: `activeOptionalSubsystems` (579), `hasActiveOptionalSubsystem` (581), and `encodeWorld` (1641). `applySubsystems` unconditionally clears flight at 4006. `PhysicsWorld.flight` is private to the world module; snapshot access needs a view/restore pair like `flexSystemView` and `restoreFlexSystem`.
- The local wrapper `putFloat` (512) detects non-finite values and calls Cartograph `putFloat`, which writes −0 as +0. `rdScalar` (445) and `rdF64` (451) likewise return +0. One writer bypasses the local wrapper: line 823 writes `m.sleepTime` directly with `w.putF64`. Exact-encoding mode must include that line.
- The generic `tvPut`/`tvGet` in `snapshot_tracked.nim` raises a compile error for strings, enums, sets, and uint64. Flight data contains all of these and needs its own codec.
- Decoding stages the whole world before `applyStage`; `restoreFromBytes` also checks destination references before applying. Keep this all-or-nothing behavior.
- `numericalAfterRestore` retains the destination's numerical configuration (`world_numerical.nim` 565–586). That configuration controls fault policy, maximum magnitude, and maximum dt. A fresh world could therefore fault differently unless FLGT stores it.
- Wind callbacks and `pairFrictionOverride` are process-local. Existing snapshots bind named winds to the destination registry.

### Flight state audit

| State | Finding | Proposed FLGT behavior |
|---|---|---|
| `env`, `timeS`, `substeps`, `liveCount` | `timeS` accumulates float64 substep durations; schedules and controller use it. | Save exactly. Recompute `liveCount` and compare. |
| `slots`, `sets`, `digests` | Parallel arrays. `addAircraft` copies the dataset. `aircraftDigest` excludes provenance. | Embed full datasets, deduplicated by exact encoded bytes including provenance. |
| Active `AircraftRecord` | Body and generation, principal axes, installed inverse mass/inertia, engine power, surfaces, direct command, modes, autopilot, controller, schedule and cursor, flags, wrench, ledger, external-edit checkpoint. | Save every field. Do not rebuild the body or retrim. |
| Inactive slots | `flDeactivate` resets the record but retains generation. Old dataset and scratch remain in parallel arrays until reuse overwrites them. | Save only `active = false` and generation. Restore default parallel entries. Preserve slot order. |
| `ControllerState` | Integrals, vertical-speed command, held command, `nextTick`, `lastUpdateS`, `forceUpdate`, `started`, `updates`. | Save all, including for direct-control aircraft. Never call `resetAutopilot` on restore. |
| Actuators and engine | Surface angles and engine power are stored on the aircraft; no separate actuator memory was found. | Save `power` and all four `surfaces` fields. |
| `FlightScratch.started` | `aircraftState` and `aircraftLastWrench` choose between initial evaluation and stored wrench. | Save. |
| `FlightScratch.controllerFlags` | `beginFlightSubstep` updates it only when the autopilot updates or reports low speed; `stepFlightSubstep` merges it into flags (477). It survives across outer frames. | **Save.** Note 370 mentioned only `started`. Omitting `controllerFlags` can change flags and flag events. The existing flight hash does not include it. |
| `FlightScratch.entry` | Publicly observable through `aircraftLastEntry`. | Save. |
| `FlightScratch.start`, `afterFlight` | Rewritten at the beginning of each active aircraft's substep. | Reset to default on restore. |
| `inFrame` | True during a flight frame. | Refuse saving; restore as false. |
| `fault` | Diagnostic containing cstring fields. | Refuse saving faulted flight worlds, even with `allowPartial`. Restore a clear fault. |
| `kernelSubsteps`, `islandRuns` | Diagnostic counters excluded from physics hash; can differ between serial and parallel runs. | Reset on restore. Exclude from exact continuation hash. |

## 3. Probe results [C]

The probe imported the flight modules and Cartograph widgets, not the whole world, and ran both float32 and float64. It is a component-level probe; world-level restore remains a build gate.

- Reverse airflow (−20, 0, z) at 100 m, with 50% power and zero surface commands:
  - For z = −0, alpha = −π. Float64 aerodynamic force was approximately (−148.787, 0, +5207.557) N.
  - For z = +0, alpha = +π. Float64 aerodynamic force was approximately (+933.302, 0, −15074.865) N.
  - Float32 gave the same signs and similar forces. Both cases raised `ffAlpha`: reverse flight is outside the F-16 table range.
  - The existing codec changed −0 to +0. Thus losing the sign in a **rigid-body velocity** can change flight forces; an exact FLGT chunk alone is insufficient.
- An exact-bit prototype round-tripped the embedded `f16-reduced` dataset and an aircraft record with an empty schedule. Re-encoding produced identical bytes.

| Precision | Dataset | Aircraft record with empty schedule |
|---|---:|---:|
| float32 | 6,105 bytes | 494 bytes |
| float64 | 10,821 bytes | 774 bytes |

  These are prototype encodings, not full world snapshot sizes. Identical aircraft should share one encoded dataset.
- Exact encoding preserved both zeros and the smallest positive and negative subnormals. It rejected NaN, +Inf, and −Inf on write and on read.
- Canonical fp-state-hash gave equal hashes for +0 and −0. Hashing raw integer bits distinguished them.
- An autopilot with fixed input advanced 40 substeps at 240 Hz, was saved between controller ticks, and advanced another 40. The exactly restored controller had 0 differing commands. A controller reset to the same held command differed on all 40 substeps, in both precisions.
- `std/json` wrote −0.0 as `-0.0` and read it back with the negative sign bit. It parsed the JSON string `"nan"` as a string. The film JSON can preserve negative zero, but consumers should not be assumed to preserve its sign.
- Cartograph `quat3d.normalize` turns a zero quaternion into the identity. The decoder must reject invalid quaternions instead of calling it.

## 4. External references

| Source | Observed behavior | Consequence [P] |
|---|---|---|
| JSBSim issue #194 [S1] | In 2019 the maintainer described exporting current aircraft state as XML initial conditions, distinct from saving the whole simulation. The user later reported discrepancies when restarting and asked about hidden state. | Do not restore by retrimming or reconstructing from public `AircraftState`. |
| JSBSim `FGFDMExec.h` [S2] | `RunIC` executes each scheduled model without integrating. Reset normally resets control-surface deflections; `DONT_EXECUTE_RUN_IC` avoids that reset. | Restoring must not rerun initialization. |
| FlightGear recordings [S3] | Records signals described by a header, including flight surfaces and gear. Recovery recordings are single-frame continuous recordings. | Keep the film take separate from continuation state. |
| MuJoCo [S4] | Integration state contains all inputs to forward dynamics; stepping two copies gives identical results. It is distinct from derived simulation state. | Classify scratch fields by whether a later step or public query reads them. |
| Jolt [S5, S6] | Saved state omits some configuration. Adding or removing bodies needs separate handling on rollback. Validation mode repeats a step to find differing state. | Save aircraft lifecycle and generations, and compare replayed steps. |
| Goldberg [S7] | +0 and −0 compare equal, but IEEE arithmetic does not always ignore the sign of zero. | Use bit comparisons in snapshot tests. |
| RFC 8949 [S8] | CBOR makes merging the two zeros an application choice. | Normalize zeros only if the application does not observe the difference. |
| RFC 8259 and RFC 8785 [S9, S10] | RFC 8259 excludes NaN and infinity. JCS requires an error for those values and serializes minus zero as `0`. | Reject non-finite values before JSON conversion. Use binary FLGT for restart; do not describe the film JSON as RFC 8785 canonical. |
| Fiedler [S11] | Deterministic lockstep requires the same inputs to produce bit-identical results; a checksum can compare physics state each frame. | Limit bit-exact guarantees to the same precision and compatible builds, as in DF-1. |

## 5. Proposed wire format and integration [P]

### 5.1 Container

- Add `ssFlight` as bit 23, `TagFlgt = "FLGT"`, rank 32, and set `NumChunkRanks = 33`. Keep NPHY version 2 and the existing header. The subsystem mask is derived from the enum.
- Write FLGT last when `w.flight.flightUsed` or a recorder is attached. Worlds without either retain their previous bytes.
- Older readers reject unknown subsystem bits in `parseHeader`, so they reject FLGT snapshots rather than silently dropping flight.
- Replace the three unsupported-flight checks. Continue to refuse other unsupported subsystems under existing rules.
- Update `tests/test_df1_world.nim` G11, which currently expects flight saves and rollback to be refused.

### 5.2 Signed zeros

Use direct exact encoding rather than a separate negative-zero mask: it adds neither an offset table nor a second decoding pass.

- When encoding a world with FLGT, write every finite float as its native IEEE-754 bits through `BinWriter.putU32` and `putU64`. When decoding a stream with `ssFlight`, read those bits with `getU32`/`getU64` and reject non-finite values.
- Implement this mode in `putFloat`, `rdScalar`, and `rdF64`, plus the direct `m.sleepTime` write at line 823. Use a thread-local flag beside `snapshotNonFinite` and reset it in `try/finally`. FLGT's own fields use the same helpers.
- Streams without FLGT retain canonical behavior in both directions. Do not change the Cartograph widget.
- FLGT saves reject any non-finite float under every numerical policy. The current encoder enforces its non-finite flag only conditionally (1650–1652).
- Preserve float32 fields as 32-bit and float64 fields, including flight time, schedule times, and the energy ledger, as 64-bit.
- Validate quaternions and restore their stored components. Do not normalize or flip quaternion signs.

### 5.3 FLGT v1 payload

All integers are little-endian. Counts and lengths are u32.

1. `version: u32 = 1`.
2. Environment, `timeS: f64`, `substeps: u64`, `liveCount: u32`.
3. Numerical configuration: policy, maximum magnitude, maximum dt.
4. World-advanced flag, used to decide whether a new recorder may attach (§7).
5. Dataset count, then each dataset and its 64-bit `aircraftDigest`. Datasets appear in first-use slot order.
6. Slot count, then each slot:
   - `active: bool` and `generation: u32`.
   - If active: dataset index, then all other `AircraftRecord` fields in declaration order. Store original unclamped schedule entries and the cursor.
   - If active: scratch `started`, `controllerFlags`, and `entry`.
7. Recorder section: absent/present flag; if present, the cursor and detector state from §6.

Primitive encoding:
- bool: 0 or 1; reject anything else.
- enum: u8 ordinal; reject unknown values.
- flag set: u32 mask; reject unknown bits.
- fixed-width integers: preserve width; write Nim `int` as 64-bit.
- string: byte count followed by bytes; preserve provenance.
- sequence: count followed by elements; array: elements in index order.
- object or tuple: declaration order.

Pair generic `fieldPairs` encoding with a compile-time check of the top-level flight types' field lists, so adding a field cannot silently change FLGT v1.

Deduplicate by comparing exact encoded bytes, including provenance. Equal `aircraftDigest` values are insufficient because provenance is excluded and digests can collide. Reject duplicate and unreferenced datasets.

An optional cache of encoded dataset bytes can be added after measuring checkpoint cost during the build. It is not required for the first implementation.

### 5.4 Validation and restore

Refuse saves during a flight frame, when the world or flight system has a latched fault (including `allowPartial = true`), or when parallel flight arrays have inconsistent lengths.

For self-contained flight saves, require `sfStaticGeometry` (the default), because aircraft refer to compound geometry. Reject flight saves without that flag.

Before applying, reject:
- unknown FLGT version, wrong precision, or unread bytes within the chunk;
- counts exceeding limits or remaining bytes, before allocation;
- non-finite values, invalid enums, booleans, and flag masks;
- zero generation, invalid dataset index, missing or stale body handle, duplicate body among active aircraft, or a non-dynamic body;
- incorrect live count, invalid aircraft dataset, or mismatched dataset digest;
- installed mass or inertia that is invalid or differs from the restored body;
- principal or checkpoint quaternions outside the initial aircraft tolerance `abs(norm − 1) <= 1e-4`;
- negative flight time, controller `nextTick < 0`, controller `lastUpdateS < 0`, or engine power outside [0, 100];
- schedule times that are negative or not strictly increasing, and cursor outside `0 .. schedule.len`;
- conflicts with another subsystem of the kind checked by `flConflict`.

Validate cross-references against staged bodies and staged subsystems. Proposed limits: 100,000 aircraft slots, 100,000 schedule entries per aircraft, 1 MiB per string, and the existing `maxTotalBytes` for the whole stream. Apply an aggregate budget to decoded schedule and provenance entries so nested collections cannot multiply allocations without bound.

Restore replaces flight state from staging. A snapshot without FLGT, including a legacy partial snapshot, clears flight and detaches the destination recorder, matching the current unconditional clear. Clear stale flight stage data when a later snapshot lacks FLGT, because checkpoint stages are reusable.

Apply saved numerical configuration for FLGT worlds before `numericalAfterRestore`. Non-flight snapshots retain the destination's configuration. The caller remains responsible for registering the same process-local callbacks.

## 6. Recorder cursor, rollback, and continuation [P]

### 6.1 Cursor

FLGT stores metadata plus state per recorded actor:
- recording identity: the initial input fingerprint;
- configuration and metadata: clock, revision, channels, thresholds, capacity limits;
- completed outer-step count, committed sample-group count, event count, next event sequence number;
- recorder status, including overflow;
- actor id, slot, generation, track interval, last observed flags, g-hysteresis bits, previous load factor, and onset value;
- cumulative fingerprint and fingerprint-journal length.

Do not store accumulated samples or events in FLGT. Never save with pending recorder data.

### 6.2 Incremental prefix fingerprint

- Initialize with a domain string and the recording identity.
- After each committed transaction—a boundary edit or a successful outer step—hash the previous fingerprint and the exact content added or changed by that transaction, including aircraft lifecycle metadata.
- Append the running value and current lengths to a compact fingerprint journal.
- Verification checks that the destination has the saved journal entry and that its fingerprint and lengths match.

Saving and checking a cursor are then independent of take length. The journal grows by one small entry per transaction.

### 6.3 Restore cases

| Saved state | Destination | Result |
|---|---|---|
| No recorder | Any | Detach destination recorder. |
| Recorder | Matching in-memory prefix | Verify, truncate samples, events, tracks, and fingerprint journal to the cursor, discard pending data, and restore detector state. |
| Recorder | Fresh world or mismatched prefix | Fail with new `seRecorderPrefixMismatch` before changing the destination. |
| Recorder | Matching continuation bundle | Validate both parts, then install world and prefix together. |
| Recorder | Explicit physics-only restore | Restore physics and detach recording. |

Automatic rollback uses the matching in-memory case. Boundary edits committed after the saved point are removed from the restored take. If a recorder later branches, equal lengths alone cannot make the old cursor match; the fingerprint detects the divergence.

A failed rollback step discards pending samples and events. A successful retry assigns the same event sequence numbers. Nonpositive finite dt remains a no-op and creates no checkpoint.

If recording overflowed, physics continues unchanged. Save the incomplete recorder status so restoring cannot turn that recording into a complete take. Exported takes are treated as repeatable read-only exports (§7), avoiding a separate finalized state.

### 6.4 Continuation bundle

Separate container `NFTK` v1:
- 4-byte magic, u32 version, u8 precision;
- length-prefixed NPHY world bytes;
- length-prefixed encoded recorder: configuration, metadata, sample groups, aircraft tracks, events, detector state, and fingerprint journal;
- CRC-32C over all preceding bytes.

Save both parts from the same world state. On load, validate the container, decode both parts into staging, recompute the prefix fingerprint, and compare it with the FLGT cursor. Install only after all checks pass. Write the bundle only on explicit request, so per-step rollback cost does not grow with the take.

### 6.5 Hashing

- Leave `worldStateHash` and `hashFlightSystem` unchanged to preserve DF-1 golden hashes.
- Add `flightContinuationHash`: encode the world as a physics-only snapshot, omitting the recorder section, and feed those bytes to `fp-state-hash.updateUint64` with a domain label and byte length. Because FLGT snapshots preserve exact bits, this distinguishes signed zeros. This internal encoding must still use FLGT exact mode.
- Hash recorder prefixes separately with the incremental fingerprint.
- Tests compare exact saved bytes and telemetry as well as hashes. FNV and CRC detect accidental differences; neither authenticates a file.

## 7. API proposed for freezing [P]

Existing world snapshot APIs remain the main entry points: `saveWorldBytes`, `saveCheckpoint`, `restoreWorldBytes`, `loadWorldBytes`, `restoreCheckpoint`, `tryStepRollback`, and `tryStepParallelRollback`.

```nim
# dynamics/snapshot_flight.nim, included by dynamics/snapshot.nim after snapshot_flex
# ssFlight: bit 23; FLGT payload version 1

type FlightRestoreMode* = enum
  frmContinueRecording   ## match existing prefix or fail; default
  frmPhysicsOnly         ## detach recording

proc saveFlightContinuation*[T: SomeFloat](w: PhysicsWorld[T]): SnapshotSaveResult
proc loadFlightContinuation*[T: SomeFloat](data: openArray[byte];
    limits: SnapshotLimits = defaultSnapshotLimits()): SnapshotLoadResult[T]
proc restoreFlightContinuation*[T: SomeFloat](w: var PhysicsWorld[T];
    data: openArray[byte];
    limits: SnapshotLimits = defaultSnapshotLimits()): SnapshotError
proc restoreFlightWorldBytes*[T: SomeFloat](w: var PhysicsWorld[T];
    data: openArray[byte]; mode: FlightRestoreMode = frmContinueRecording;
    limits: SnapshotLimits = defaultSnapshotLimits()): SnapshotError
proc detachFlightRecorder*[T: SomeFloat](w: var PhysicsWorld[T])
proc flightContinuationHash*[T: SomeFloat](w: PhysicsWorld[T]): uint64
```

Add internal `flightSystemView` and `restoreFlightSystem` to `world_flight.nim`. `flightContinuationHash` raises `FlightError` if the world cannot be saved.

Recorder and export API, completing note 370:

```nim
proc attachFlightRecorder*[T: SomeFloat](w: var PhysicsWorld[T];
    ids: openArray[(AircraftId, string)]; cfg: FlightRecorderConfig;
    metadata: FlightTakeMetadata)
proc addRecordedAircraft*[T: SomeFloat](w: var PhysicsWorld[T];
    s: AircraftSet[T]; init: AircraftInit[T]; actorId: string): AircraftId
proc flightTakeJson*[T: SomeFloat](w: PhysicsWorld[T];
    allowPartial: bool = false): string
proc writeFlightTake*[T: SomeFloat](w: PhysicsWorld[T]; path: string;
    allowPartial: bool = false)
proc readFlightTake*(data: string; limits: FlightTakeLimits = defaultFlightTakeLimits()): FlightTake
func sampleFlightTake*(take: FlightTake; actorId: string; tick: float64): FlightTakeSample
```

Reject plain `addAircraft` while a recorder is attached, before creating the body, so every recorded aircraft has a caller-assigned actor id. Exporting includes the final committed state in the output without changing the world, and leaves recording active. Repeated exports at the same state are identical.

Initial-world check: no existing outer-step counter was found on `PhysicsWorld`. Add an internal boolean set after any advancing outer step, including steps before aircraft exist. Save it in FLGT. When restoring a snapshot without FLGT, conservatively mark the world ineligible to attach a new recorder. Zero-dt steps do not set the flag. Exclude it from `worldStateHash`.

Other choices left open by note 370:
- Sort substep events by substep, then intra-substep phase (schedule application, then evaluation and thresholds), then actor order, event kind, and target.
- Preserve finite signed zeros in film JSON using native-precision round-trip values. Reject NaN and infinities before conversion.
- Reject interpolated playback queries across an external edit or removal; exact stored samples remain queryable.
- Keep note 370's default 60 Hz export, linear position, shortest-arc SLERP, and event thresholds.

## 8. Cartograph

Checked `widget.json`, `src/`, and `tests/` under `.cartograph/library/universal`. All four source and test directories are identical to the corresponding vendored `cg/` copies. Import the vendored modules.

| Widget | Checked signatures and tests | Fit |
|---|---|---|
| `universal-binary-codec-nim` 1.0.0 | `putU8/U16/U32/U64`, `putI32`, `putBool`, `putF32`, `putF64`, `putFloat[T]`; corresponding `get*(r, buf, dst): bool`; `putBytes`, `beginChunk`, `endChunk`, `readCount(r, buf, maxCount, minRecordBytes)`, `crc32c`. Tests require −0 canonicalization on write and read, NaN/Inf rejection, truncation handling, count caps, and chunk checks. | Direct for framing and raw integer writes. Use integer functions for exact flight floats; leave the widget unchanged. |
| `universal-fp-state-hash-nim` 1.0.0 | `initFpStateHasher(seed = FnvOffsetBasis64)`, `updateUint64(h, value)`, `updateFloat[T](h, value)`, `updateFloats[T](h, values)`, `finish(h): uint64`. Tests cover signed-zero normalization, ordering, and repeatability. | Direct for existing canonical hashes and, through `updateUint64`, exact hashes and recorder prefixes. |
| `universal-finite-check-nim` 1.1.0 | `isFiniteBits[T](x)`, `allFinite3`, `allFinite4`, `firstBad(xs): int`, `allFinite(xs)`, `withinBound`, `firstOutside`. Float32/float64 tests include ±0, subnormals, NaN, infinities, arrays, and allocation. | Direct for save, load, and JSON export. |
| `universal-quat3d-nim` 1.0.0 | `quat[T](x, y, z, w)`, `norm`, `normalize`, `dot`, `rotate`, `conj`, `nlerp`, `slerp`. Tests cover double cover, interpolation endpoints, and zero/extreme normalization. | Use `norm` to validate stored quaternions. Use interpolation only for playback. `normalize` converts zero quaternions to identity. |

Also searched current library and department widget descriptions for snapshot, rollback, serialization, checkpoint, and event widgets. `universal-pair-events-nim` already tracks world contacts; reuse restored world contact state. That search found no separate generic snapshot widget. No Cartograph files, deployments, releases, or merges were changed.

## 9. Test plan for Cycle 362 [P]

Run in float32 and float64. Keep T1–T11 from note 370 for export. Replace its T12 and T13 with the following tests, preferably in one test file.

| Gate | Test | Pass criterion |
|---|---|---|
| S1 Round trip | Save before first step, after first step, between controller updates, and after manual control changes. Use direct, bypass, and autopilot modes and a custom dataset with distinct provenance. Restore into a fresh world. | Immediate telemetry, including `aircraftLastEntry`, matches bit for bit. Re-saved bytes match. |
| S2 Continuation | Save mid-flight, restore, and continue through `step`, `tryStep`, and `stepParallel`. Cross two controller ticks and a scheduled command. Include a low-speed case that leaves controller flags set. | Every continued step has equal exact hashes and telemetry; exported takes are byte-identical. |
| S3 Signed zeros | Put −0 into rigid-body velocity, rigid orientation, aircraft commands, datasets, controller, and sleep time. Include the reverse-airflow state from §3 and subnormal values. | Restored bits match. Continuation matches the uninterrupted world in serial and parallel runs at the same precision. |
| S4 Compatibility | Save a non-flight world containing −0. Restore old v1 and v2 snapshots into a flight world. | Non-flight bytes remain unchanged. Legacy restore clears flight and detaches recording. |
| S5 Lifecycle | Remove and reuse a slot, remove all aircraft, save, restore, and add another aircraft. Save two aircraft sharing one dataset and a third with different provenance. | Old ids remain stale; generations and datasets match; first two share one dataset. |
| S6 Invalid input | Truncate within FLGT; corrupt CRC; with recomputed CRC, change version, mask, counts, enums, booleans, flag bits, handles, bodies, dataset references, cursors, and quaternions; inject NaN/Inf. Use wrong precision. | Each fails with a defined error and leaves destination world and recorder unchanged. |
| S7 Save refusal | Try saving during a frame, after a fault, with non-finite flight data, and without static geometry. | Save fails and previous checkpoint remains valid. |
| S8 Rollback | With both rollback entry points, force a fault after generating substep events. Repair and retry. Also restore an earlier checkpoint after a boundary edit. | No abandoned events; retry equals uninterrupted run; detector state restored. |
| S9 Recorder continuation | Restore a recorded world into a fresh world; then use the continuation bundle; then use explicit physics-only restore. Test equal-length divergent histories. | Missing or divergent prefix fails atomically. Bundle recreates identical JSON. Physics-only continuation has identical physics. |
| S10 Numerical configuration | Save with custom numerical policy and limits; load into a fresh world. Restore a good checkpoint into a faulted destination. | Configuration and subsequent fault behavior match the saved world; good checkpoint clears the fault. |
| S11 Hash separation | Enable/disable recording; save worlds differing only by signed zero. | Existing world hash follows DF-1. Exact continuation hash differs for signed zero and ignores recording. |
| S12 Cost recording | Take checkpoints of physically identical worlds with short and longer recordings. | Recorder history length does not increase world checkpoint size. Report sizes and times during the build. |

Use the 90 s two-aircraft scene from note 370 §9 as the realistic viability proof. Run it through public stepping APIs, save a continuation bundle at 37.5 s, restore in a fresh process, and continue to 90 s. Compare the complete exported take with an uninterrupted run. Add one rollback and retry in a separate run of that scene.

## 10. Items for the Cycle 362 freeze

- Confirm direct exact encoding of all floats in snapshots containing FLGT.
- Confirm the strict default for missing recorder prefixes and the requirement for embedded static geometry.
- Confirm restoring numerical configuration from FLGT.
- Confirm recorder export semantics and the initial-world tracking flag.
- Freeze the remaining event timestamp question OQ-DF-27 with the consumer if possible.

## 11. Sources

- **S1.** JSBSim, *Checkpointing JSBSim*, issue #194, 2019. https://github.com/JSBSim-Team/jsbsim/issues/194
- **S2.** JSBSim, `src/FGFDMExec.h`. https://raw.githubusercontent.com/JSBSim-Team/jsbsim/master/src/FGFDMExec.h
- **S3.** FlightGear, *Flightgear recordings*. https://gitlab.com/flightgear/flightgear/-/raw/next/docs-mini/README-recordings.md
- **S4.** MuJoCo, simulation programming documentation, integration state. https://raw.githubusercontent.com/google-deepmind/mujoco/main/doc/programming/simulation.rst
- **S5.** Jolt Physics, `Jolt/Physics/StateRecorder.h`. https://raw.githubusercontent.com/jrouwe/JoltPhysics/master/Jolt/Physics/StateRecorder.h
- **S6.** Jolt Physics, architecture documentation, "Rolling Back a Simulation". https://raw.githubusercontent.com/jrouwe/JoltPhysics/master/Docs/Architecture.md
- **S7.** David Goldberg, "What Every Computer Scientist Should Know About Floating-Point Arithmetic", section "Signed Zero". https://docs.oracle.com/cd/E19957-01/806-3568/ncg_goldberg.html
- **S8.** C. Bormann, P. Hoffman, RFC 8949, *Concise Binary Object Representation (CBOR)*, §4.2.2. https://www.rfc-editor.org/rfc/rfc8949.txt
- **S9.** T. Bray, RFC 8259, *The JavaScript Object Notation (JSON) Data Interchange Format*, §6. https://www.rfc-editor.org/rfc/rfc8259.txt
- **S10.** A. Rundgren, B. Jordan, S. Erdtman, RFC 8785, *JSON Canonicalization Scheme*, §3.2.2.3 and Appendix B. https://www.rfc-editor.org/rfc/rfc8785.txt
- **S11.** Glenn Fiedler, "Deterministic Lockstep". https://gafferongames.com/post/deterministic_lockstep/
