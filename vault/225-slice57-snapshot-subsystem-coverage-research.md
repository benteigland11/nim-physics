# Note 225 — Cycle 224 (Slot 0, Build Slice 57 Research): Snapshot Coverage Wave 1 — Serializing Cosserat Rods, Marine Hydrodynamics & Mooring Lines in the "NPHY" Stream

- **Date:** 2026-12-27
- **Cycle:** 224 (Slot 0 — Research, synthesis & vault building; Odd Hardening, Usability, Performance & External Validation track -> Build Slice 57)
- **Target Build Slice:** 57 (odd = Hardening), built at Cycle 227
- **Prior notes:** 209–212 (Slice 53 snapshot/rollback), 216 (Slice 54 marine), 224 (Slice 56 mooring)

---

## 1. Why this question

All five original Hardening Backlog items are marked DONE in `OPEN_QUESTIONS.md`, so I picked the next hardening bottleneck from what the engine does today. Checkpoints and rollback from Slice 53 only work for rigid-body worlds. `snapshot.nim` `hasActiveOptionalSubsystem` makes `saveCheckpoint` / `saveWorldBytes` return `seUnsupportedActiveSubsystem` whenever **any** of 10 optional subsystems is active. These are articulations, cosseratRods, mpmSystems, emSystem, aeroSystem, vehicleSystem, orbitalSystem, marineSystem, mooringSystem and fractureSystem. `allowPartial = true` sets `sfPartial` and silently drops them. Since Slice 40, every creative slice has added another subsystem that cannot be checkpointed. That debt grows with each new feature, which is a usability problem: rollback netcode, replay, determinism debugging and save games don't work for any non-rigid scene.

**Question for Slice 57:** Can the NPHY snapshot cover a first wave of optional subsystems bit-exactly through the real `step()` / `stepParallel()` API? The wave is the coupled ocean stack: cosseratRods, marineSystem and mooringSystem. Requirements: v1 snapshots stay readable, older decoders reject newer streams loudly instead of silently dropping state, and `snapshot -> restore -> step N` gives the same `worldStateHash` as `step N` with no snapshot.

## 2. Reference-engine findings (cited)

- **Jolt Physics `StateRecorder`.** `PhysicsSystem::SaveState` / `RestoreState` take an `EStateRecorderState` bitmask (`None = 0, Global = 1, Bodies = 2, Contacts = 4, Constraints = 8, All`). The docs say only state modified by the simulation is saved, not configuration. State can be split into parts covering disjoint sets of bodies, constraints and contacts. A **validation mode** (`SetValidating`) compares bytes on restore to check determinism. Sources: https://jrouwe.github.io/JoltPhysics/class_state_recorder.html and https://jrouwe.github.io/JoltPhysics/_state_recorder_8h.html
  - *Takeaway:* an explicit per-component mask in the stream, plus a validate-on-restore mode. Our worldStateHash comparison already plays the validation role.
- **MuJoCo `mjtState`.** `mj_getState` / `mj_setState` / `mj_copyState` take component bitfields. `mjSTATE_PHYSICS` = `qpos, qvel, act, history, plastic`. `mjSTATE_FULLPHYSICS` adds time and the remaining time-advancing state. `mjSTATE_INTEGRATION` is "the entire set of inputs to the forward dynamics", including `qacc_warmstart`. The docs stress that warmstarts are critical for perfect numerical reproducibility when loading a non-initial state. Source: https://mujoco.readthedocs.io/en/stable/programming/simulation.html
  - *Takeaway:* the subsystem warm-start state must be saved, otherwise rollback is not bit-exact. For us that means mooring `tensionLambda`, `lambdaEndA/B` and rod `lambdaV/lambdaU`. Marine Prony radiation memory `pronyStates` is integrated state and must also be saved.
- **Rapier serialization.** With `serde-serialize`, the whole `PhysicsWorld` (or its context components) serializes, for example with bincode. Pipelines and **event handlers are skipped**. A deserialized context only makes sense where the same entity identifiers exist. Source: https://rapier.rs/docs/user_guides/templates/serialization
  - *Takeaway:* callbacks and closures are skipped by design. That is the rule for our `aeroSystem.wind: AeroWindFn[T]` and `pairFrictionOverride` proc fields. Body handles inside subsystems must be checked against the restored slot table.

## 3. Audit of the live code (this wake)

### 3.1 NPHY v1 format facts that matter (`src/nim_physics/dynamics/snapshot.nim`, 1,401 LOC)
- 24-byte header. `SnapshotFormatVersion = 1` must match exactly at offset 4, or the result is `seUnsupportedVersion`. The flags byte at offset 7 rejects unknown bits (`fl and 0xFC` gives `seBadFlags`). **The u32 at offset 16 is reserved and must be 0**, otherwise `seBadFlags`. CRC-32C is at offset 20.
- Chunks: `walkChunks` uses a fixed `array[9, ChunkSpan]` and `tagRank` (WCFG, AREN, SLEP, CACH, JNT1, PEVT, MESH, HFLD, COMP), in canonical order. **Unknown tags (rank -1) are skipped silently.** That's harmless today but dangerous for subsystem data: an old decoder would drop mooring state without an error. The fix is to make older decoders fail loudly through the header (see §4.2).
- Binary primitives come from Cartograph `universal-binary-codec-nim` v1.0.0. It has scalar `putFloat` / `getFloat` and no bulk sequence helpers.

### 3.2 Subsystem state inventory (all three are plain value data: no `ref`, no closures)
- **cosseratRods** (`seq[CosseratRod3D[T]]`; `core: CosseratRodCore[T]` from widget `universal-cosserat-rod3d-nim`, plus `attachments: seq[RodAttachment[T]]`):
  - Integrated state: `pos, prevPos, vel, rot, prevRot, angVel`.
  - Warm start: `lambdaV, lambdaU`.
  - Configuration: `nNodes, nElems, closed, radius, solveMode, iterations, selfCollision, friction, damping, invMass, invInertia, restLen, restCurv, kv, ku, planes, extForce, extTorque`.
  - Attachments hold a `BodyHandle`, which must be checked against the restored slot table.
- **marineSystem** (`MarineSystem[T]`):
  - `env: MarineEnv[T]` (`waterY, rho, g, depth, nWaves, waves: array[MaxWaveComps, WaveComp[T]]`), `time: T`, `bodies: seq[MarineBody[T]]`.
  - Each body holds `body: BodyHandle`, `parts: seq[MarineHullPart[T]]` (analytic sphere or compact CSR polyhedron), `addedMass: AddedMass6[T]`, Prony terms, **`pronyStates: array[6, PronyState[T]]`** (integrated radiation memory `zr, zi`), and `last*` telemetry (read-only output). `scratch: MarineScratch[T]` is derived.
- **mooringSystem** (`MooringSystem[T]`):
  - `lines: seq[MoorLine[T]]`, `endBodies: seq[(BodyHandle, BodyHandle)]`, `env: MoorEnv[T]`, `time`, `useMarineEnv`, `lastSampleTime`, `substepCount`.
  - Each `MoorLine[T]` holds:
    - Integrated state: `pos, prevPos, vel` (in a line-local frame relative to `origin`).
    - Warm start: `tensionLambda, lambdaEndA/B`.
    - Configuration: `lineType, nSegments, unstretchedLength, l0, origin, mass, extraMass, extraVol, extForce, velDamping, iterations, active, fixedA/B`, plus `endA/endB: MoorEnd[T]` with `bodyIndex: int32`.
    - **Fields whose status is unknown — derived or read before write?** `tangent, invMPar, invMPerp, fluidU, fluidDuDt, fluidEta, compressiveCount`.
- **Not serializable as-is (record honestly, defer):**
  - `aeroSystem.wind: AeroWindFn[T]` is a proc. It needs a user-supplied callback registry or ID, the way Rapier skips event handlers.
  - `PhysicsWorld.pairFrictionOverride` is a proc plus `userPtr`. It is already outside v1, and the user must reinstall it.

## 4. Proposed design (to be probed in Slot 1 and frozen in Slot 2)

### 4.1 Scope
New chunks `ROD1`, `MARN` and `MOOR`, with canonical ranks 9, 10 and 11 after `COMP`. Order matters: mooring samples waves at `marineSystem.time - h`, so marine is decoded before mooring. `hasActiveOptionalSubsystem` no longer counts the three covered subsystems. `activeOptionalSubsystems` keeps listing the 7 still-uncovered ones, so the error message stays honest.

### 4.2 Versioning and fail-loud compatibility — two options for Slot 1
- **Option A (preferred):** bump `SnapshotFormatVersion` to 2 and give the old reserved u32 at offset 16 a new role as a `subsystemMask` (bit 0 ROD1, bit 1 MARN, bit 2 MOOR). Decoders accept v1 (mask must be 0, no subsystem chunks) and v2. Each set bit requires its chunk, each chunk requires its bit, and a mismatch gives `seBadChunkLayout`. A v1-only decoder rejects v2 with `seUnsupportedVersion`, which is loud. This works like Jolt's `EStateRecorderState` mask.
- **Option B:** keep v1 and only use the reserved u32. Old decoders also fail loudly (`seBadFlags`), but the error is misleading. Rejected unless Slot 1 finds a reason v1 identity matters (for example a golden-bytes test).
- `walkChunks` grows to `array[12, ChunkSpan]`. Unknown tags are still skipped, so the format stays forward-extensible for future optional, non-semantic chunks.

### 4.3 Restore semantics
- Full replace: `cosseratRods`, `marineSystem` and `mooringSystem` are overwritten even when the snapshot has no chunk, in which case they are reset to their init defaults. This matches how v1 replaces bodies and joints, and prevents stale subsystem state surviving a rollback.
- Every `BodyHandle` in rod attachments, marine bodies and mooring `endBodies` must be alive in the restored slot snapshot (`snapAlive`), otherwise `seInconsistentState`. Mooring `MoorEnd.bodyIndex` must equal the dense index of its handle after restore. Slot 1 must check whether this is recomputed per step or cached.
- Scratch is rebuilt, not serialized: `MarineScratch` and the derived BVH. Read-only telemetry (`last*`) is serialized, because `worldStateHash` and users may read it right after a restore. Slot 1 decides this by probe.
- Decode into the `SnapshotStage[T]` first, as v1 does, so a corrupt subsystem chunk leaves the world untouched, keeping the all-or-nothing guarantee of Slice 53.
- New `SnapshotLimits` fields: `maxRods`, `maxRodNodes`, `maxMarineBodies`, `maxHullElements`, `maxMoorLines`, `maxMoorNodes`. Counts go through `rdCount` with min-record-byte guards.

### 4.4 Slot 1 probes (empirical, ephemeral, nothing committed to `src/`)
1. **Read-before-write probe:** for each "unknown status" field in §3.2, run a coupled mooring + marine + rod scene for N steps, zero or poison that field (NaN) at step k, step on, and compare `worldStateHash` with an unpoisoned run. Unchanged hash means derived (skip it); changed means it must be serialized.
2. **`bodyIndex` probe:** after removing and re-adding a body (which changes dense indices), does mooring re-resolve `bodyIndex` from `endBodies` every step?
3. **Wave time probe:** confirm that restoring `marineSystem.time` and `mooringSystem.lastSampleTime` reproduces the wave phase bit-exactly in f32 and f64.
4. **Size and speed baseline:** bytes and encode/decode time for the Slice 56 benchmark scene (4 lines x 32 segments + buoy) and a 1,000-node rod. This decides whether bulk float-sequence helpers are worth it (§5).

## 5. Cartograph

- **Searched** `.cartograph/library/universal/` for codec, serial, snapshot, state, hash, rod, marine and mooring. Found `universal-binary-codec-nim` v1.0.0 (reuse), `universal-fp-state-hash-nim` (already used by `worldStateHash`, reuse for the S57 equality gates), and the three subsystem widgets `universal-cosserat-rod3d-nim`, `universal-marine-hydro3d-nim` and `universal-mooring-cable3d-nim` (data types only). There are no snapshot or state-recorder widgets and no matching department (`.cartograph/departments/` holds only `woodworking`).
- **Extraction candidate:** `universal-binary-codec-nim` **v1.1.0** with bulk `putFloatSeq` / `getFloatSeq` (and `putVec3Seq`-style strided helpers kept generic over `T`), each with a finiteness check option. Only if probe 4 shows that per-element calls matter. Never edit `.cartograph/library/`. Use the create/validate/checkin flow for a version bump.
- Codec logic stays in the engine (`snapshot.nim`). The subsystem widgets stay plain data, with no serialization dependency added to them.

## 6. Draft test plan for Slice 57 (to be frozen in Slot 2)

- **S57-1 Round-trip bit-exactness:** for each subsystem alone and for all three coupled, `save -> restore -> step 240` gives the same `worldStateHash` as stepping 240 without a snapshot. Run in f32 and f64, through `step()` and `stepParallel()` (T1, T4, T8), with snapshots taken mid-motion (at steps 60 and 137).
- **S57-2 Rollback loop:** 10 checkpoint/rollback/re-simulate cycles on the moored buoy in waves. The final hash equals a straight run, and steady state has zero allocations (reusing `WorldCheckpoint.scratchBytes` and the stage).
- **S57-3 Compatibility:** golden v1 bytes from a Slice 53 rigid scene still restore. A v2 stream with a mask bit but no chunk (or a chunk but no bit) gives `seBadChunkLayout`. A v2 stream fed to a simulated v1 parser gives `seUnsupportedVersion`.
- **S57-4 Adversarial corruption sweep:** truncate and bit-flip every byte offset in each new chunk (with CRC re-patched). Every case returns an error, the world is untouched (its hash is unchanged), and nothing crashes.
- **S57-5 Handle validation:** a dangling body handle in a rod attachment, marine body or mooring end gives `seInconsistentState`.
- **S57-6 Honest partial reporting:** with aero wind or articulations active, `activeOptionalSubsystems` lists only the uncovered subsystems. `seUnsupportedActiveSubsystem` is still returned without `allowPartial`.
- **S57-A Adversarial parameter sweep:** N in {1, 8, 64, 256} mooring segments x rod nodes in {2, 32, 512} x wave steepness in {0, 0.05, 0.12} x snapshot step in {1, 17, 240}. Each case round-trips bit-exactly.
- **Regression:** the full `nimble test`, `nimble verify_pkg` (clean install plus external import), and a new snapshot size/timing row in `benchmarks/`. Update `examples/mooring_cable.nim` to show checkpoint and rollback.

## 7. Next

**Cycle 225 (Slot 1):** run the probes in §4.4 and decide between Option A and Option B. Also decide whether the binary codec v1.1.0 extraction is worth doing.
