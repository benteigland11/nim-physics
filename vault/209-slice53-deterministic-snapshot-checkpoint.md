# Note 209 — Build Slice 53 Research (Cycle 208, Slot 0): Deterministic Binary World Snapshot, Checkpoint & Rollback

**Track:** Odd Hardening, Usability, Performance & External Validation Track (Cycles 208–211 -> Build Slice 53)  
**Date:** 2026-12-26 (Cycle 208, Slot 0)  
**Status:** Target selected, literature & Cartograph audited, live Nim 2.4.4 prototype verified (`f64`/`f32` x `ARC`/`ORC`, `0` steady-state allocs)

---

## 1. Engine-Wide Hardening & Usability Audit

With Build Slice 52 shipped, `nim-physics` stands at **44,447 LOC** across **204 `src/` files**, **53/53 `nimble test` PASS (`778 [OK]`, `0 [FAILED]`)**, **11/11 `nimble examples` PASS**, **3/3 `nimble verify_pkg` PASS**, **166/166 `nimble bench_allocs` = `0.00` allocs/step**, and **45/45 = 100.0% live Cartograph widgets (0 deferred)**. All four original items in the Hardening & Usability Backlog (`vault/OPEN_QUESTIONS.md`) are closed.

A live codebase audit evaluated four candidate hardening/usability targets for Build Slice 53:

| Candidate | Observed Codebase Evidence | Impact & Cartograph Leverage | Decision |
| :--- | :--- | :--- | :--- |
| **A. Deterministic Binary World Snapshot, Checkpoint & Rollback** | **0** serialization, snapshot, checkpoint, save/load, or rollback procs anywhere in `src/nim_physics/` (only `worldStateHash`). Zero binary-codec widgets in `.cartograph/library/universal/` (0/45). | **Highest usability + hardening impact.** Unlocks rollback netcode, zero-alloc RL/MPC branching rollouts, deterministic crash/repro dumps, and time-travel debugging. Creates NEW reusable Cartograph widget `universal-binary-codec-nim` v1.0.0 (**46/46 = 100.0% live**). | **SELECTED (Build Slice 53)** |
| **B. `world.nim` Substep Unification & `enableWarmStarting=false` Determinism Fix** | `src/nim_physics/dynamics/world.nim` is **6,787 LOC** with **7 duplicated substep sites** (L5923–6745). Live probe proved **4 of 7 paths** (`soColoredSimd` f64 fallback, `islandTaskWorker`, `stepParallel` `soCanonical`, `stepParallel` colored serial fallback) omit `else: resetContactImpulses`, causing real serial-vs-parallel hash divergence when `enableWarmStarting = false`. | Real correctness bug & maintainability win (~300 LOC internal cleanup), but adds no new user-facing capability or Cartograph widget. | **Queued as Hardening Backlog Item #5 (Slice 55)** |
| **C. External Validation Wave 2 (Slices 46–52) & `README.md` Refresh** | `tests/test_slice45_external_validation.nim` covers rigid/joint/fluid scenes; Slices 46–52 have strong unit/analytical gates (8–10 gates each), while `README.md` (110 LOC) still cites `vault/ # Research notes (001–164)`. | Valuable polish, lower architectural leverage than full world snapshot/rollback. | **Queued (Slice 55/57)** |
| **D. Runtime / Scaling / Fluid LOC Refactor** | `pbf_solver.nim` (9,263 LOC) and `multiphysics_world.nim` (8,864 LOC) are large, but `bench_allocs` is 166/166 `0.00` allocs/step and all 53 tests pass cleanly. | No active performance regression. | **Deferred** |

### Live Diagnostic Probe: `world.nim` `enableWarmStarting = false` Divergence (Logged for Backlog #5)

To document Candidate B quantitatively before queuing it, we ran a live Nim 2.4.4 probe on a 4-box stack (`dt = 1/60`, 60 steps, `enableWarmStarting = false`, 2-thread `ForkJoinPool`):

- `soCanonical` serial: `0x2EFC8F2A7F18F5F0` vs `soCanonical` parallel: `0x74D2DA6301E7763A` (**`serial == parallel: false`**)
- `soColoredScalar` serial: `0xF6D55449386DD97F` vs `soColoredSimd` serial (`f64` fallback): `0xA6A291E8CD9BF131` (**`false`**)
- `soColoredScalar` parallel: `0xA6A291E8CD9BF131` (**`serial == parallel: false`**)

Root cause: lines 6054–6057, 6372–6378, 6663–6665, and 6720–6725 of `src/nim_physics/dynamics/world.nim` omit the `else: resetContactImpulses(...)` branch that lines 5938–5939, 5976–5977, 6017–6018, and 6316–6322 execute. Logged in `vault/OPEN_QUESTIONS.md` as Hardening Backlog Item #5.

---

## 2. Literature & Reference-Engine Analysis

1. **Jolt Physics (`StateRecorder` / `PhysicsSystem::SaveState` / `RestoreState`, Jolt 5.3.0):**
   - Separates *simulation-mutated state* (`EStateRecorderState::All` — body poses/velocities, sleep state, contact cache, constraint warm-start impulses) from static creation settings, supporting fast rollback for predict-rollback netcode (`jrouwe/JoltPhysics` Discussion #1034).
   - Provides `StateRecorder::SetValidating(true)` to compare a re-saved stream byte-for-byte against an earlier snapshot for determinism debugging.
   - Limitation noted in Jolt docs: adding/removing bodies between frames breaks `RestoreState` unless bodies are removed/re-added with matching `BodyID`s — motivating our full `GenSlotTable` snapshot for true create/destroy-safe rollback.
2. **MuJoCo (`mjtState`, `mj_getState`, `mj_setState`, `mj_stateSize`):**
   - Defines explicit composable state bitflags (`mjSTATE_TIME`, `QPOS`, `QVEL`, `WARMSTART`, `CTRL`, `XFRC_APPLIED`, `USERDATA`, etc.) packed into a flat pre-allocated buffer so RL/MPC rollouts perform **zero dynamic allocations** per reset.
   - Explicitly includes `mjSTATE_WARMSTART` because warm-started solver impulses are part of the dynamical state for bit-exact continuation.
3. **Rapier Physics (`serde`/`bincode` Serialization & `dimforge/rapier#910`):**
   - Serializes the full `PhysicsWorld` into a portable `Vec<u8>` with `enhanced-determinism` for cross-platform rollback netcode.
   - **Critical lesson (`dimforge/rapier#910`, fixed in Rapier 0.33 / Parry 0.26.1):** omitting broadphase BVH internal workspace/fat-AABB state from snapshots caused silent post-restore non-determinism in rollback netcode. Any BVH rebuild or update on restore MUST be empirically verified for bit-exactness across both resting stacks and high-speed speculative-contact scenes.
4. **Canonical IEEE-754 Binary Framing & Integrity:**
   - Little-endian fixed-width wire encoding with IEEE-754 signed-zero normalization (`-0.0 -> +0.0`, matching `universal-fp-state-hash-nim`).
   - Castagnoli CRC-32C (polynomial `0x1EDC6F41`, reflected `0x82F63B78`, RFC 3720 / iSCSI) over header + tagged length-prefixed chunks catches single-bit flips, burst errors, and silent truncation without external dependencies.
   - Explicit allocation-cap guards on every decoded length prefix prevent OOM / DoS on malformed or adversarial byte streams.

---

## 3. Cartograph Library & Department Audit

Inspected `.cartograph/departments/` (`woodworking`) and all **45 widgets** in `.cartograph/library/universal/` plus installed `cg/` widget metadata:

- **Binary Codec / Serialization / Snapshot widgets found:** **0 / 45**.
- **Related installed widgets inspected on disk:**
  - `universal-fp-state-hash-nim` (`cg/universal_fp_state_hash_nim/src/fp_state_hash_lib.nim`): 64-bit FNV-1a hasher with `-0.0 -> +0.0` canonicalization. Confirms our canonical float-bit convention; does not encode/decode streams.
  - `universal-gen-arena-nim` (`cg/universal_gen_arena_nim/src/gen_arena_lib.nim`): `GenSlotTable` stores `slots: seq[SlotEntry]`, `freeQueue: seq[uint32]`, `freeHead: int`, `denseToSlot: seq[uint32]` as **private** fields. **Action for Slot 1:** design a minimal, zero-alloc snapshot/restore API (`exportSlotTable` / `restoreSlotTable` or indexed getters + `restoreRaw`) so `BodyArena[T]` preserves exact handle generations and FIFO `freeQueue` order across body remove+add+rollback without ABA bugs (candidate v1.2.0 upgrade to `universal-gen-arena-nim`).
  - `universal-dynamic-bvh3d-nim` (`cg/universal_dynamic_bvh3d_nim/src/dynamic_bvh3d_lib.nim`): `nodes`, `root`, `freeList`, `nodeCount` are private; `update` and `fatBounds` are exported. **Action for Slot 1:** test high-speed speculative-contact scenes (Rapier #910 check) to verify whether in-place `update(..., zeroVec3)` / deterministic rebuild suffices or if `DynamicBvh3D` needs a v1.3.0 fat-AABB/node snapshot helper.
  - `universal-pair-events-nim` (`cg/universal_pair_events_nim/src/pair_events_lib.nim`): `PairEventTracker.prev` is already exported (`prev*`), enabling direct zero-alloc serialization of frame-to-frame contact lifecycle state.

### Planned NEW Cartograph Widget: `universal-binary-codec-nim` (v1.0.0)
- **Scope:** Zero-dependency, generic-float (`float32`/`float64`), zero-steady-state-allocation little-endian binary reader/writer (`BinWriter` / `BinReader`):
  - Primitive codecs: `u8/u16/u32/u64`, `i32/i64`, `bool`, canonical IEEE-754 `f32/f64` (`-0.0 -> +0.0`), `writeFloat[T: SomeFloat]`, raw byte slices.
  - O(1) length-prefixed tagged chunk framing: `beginChunk(id: uint16)` / `endChunk(pos: int)` (in-place backpatching, zero auxiliary buffers) + forward-compatible `skipChunk`.
  - Fast 256-entry lookup-table Castagnoli CRC-32C (`crc32c`, reflected `0x82F63B78`) + non-raising `BinCodecError` enum (`bceOk`, `bceTruncated`, `bceBadMagic`, `bceBadVersion`, `bcePrecisionMismatch`, `bceBadChecksum`, `bceInvalidEnum`, `bceLimitExceeded`, `bceTrailingBytes`).
- Advances Gate 4 Cartograph ledger from **45/45 -> 46/46 (100.0% live, 0 deferred)**.

---

## 4. Proposed Build Slice 53 Architecture & API

### Two-Tier Snapshot & Rollback API (`src/nim_physics/dynamics/snapshot.nim`, re-exported from `src/nim_physics.nim`)

1. **Tier 1 — Zero-Alloc In-Memory Checkpointing (RL / MPC / Rollback Netcode):**
   - `WorldCheckpoint* = object` wrapping a reusable `BinWriter` buffer (`initWorldCheckpoint(initialCap = 65536)`).
   - `saveCheckpoint*[T: SomeFloat](w: PhysicsWorld[T]; cp: var WorldCheckpoint)` — **0.00 steady-state heap allocs**.
   - `restoreCheckpoint*[T: SomeFloat](w: var PhysicsWorld[T]; cp: WorldCheckpoint): SnapshotError` — in-place buffer reuse (**0.00 steady-state heap allocs** when topology fits existing capacity).
2. **Tier 2 — Portable Versioned Binary Wire Format (`"NPHY"` v1):**
   - `saveWorldBytes*[T: SomeFloat](w: PhysicsWorld[T]): seq[byte]`
   - `restoreWorldBytes*[T: SomeFloat](w: var PhysicsWorld[T]; data: openArray[byte]): SnapshotError`
   - `loadWorldBytes*[T: SomeFloat](data: openArray[byte]): SnapshotLoadResult[T]` (constructs a fresh `PhysicsWorld[T]` from bytes).
   - Header: `"NPHY"` (4 B) | `version: uint16` (1) | `scalarBytes: uint8` (4 or 8) | `flags: uint8` | tagged chunks (`id: uint16`, `len: uint32`, payload) | trailing `crc32c: uint32`.
3. **Core + Optional Tagged Chunks:**
   - **Core chunks (always present):** `ChunkConfig` (`SolverConfig` + `SleepConfig`), `ChunkArenaTable` (`GenSlotTable`), `ChunkBodies` (`states`, `sims`, `metas` + `sleepTrackers`), `ChunkJoints` (`joints` + `lastBrokenJoints`), `ChunkContactCache` (`cache.prev`), `ChunkPairEvents` (`pairEventTracker.prev`).
   - **Static geometry chunks (emitted only when non-empty):** `ChunkStaticMeshes`, `ChunkHeightFields`, `ChunkCompounds`.
   - **Optional subsystem chunks (emitted only when active/non-empty):** `ChunkArticulations` (incl. `artGenCounter`), `ChunkCosseratRods`, `ChunkMlsMpm`, `ChunkEm`, `ChunkAero`, `ChunkVehicle`, `ChunkOrbital`, `ChunkFracture`.
   - Unknown chunk IDs are skipped safely via `payloadLen` for forward compatibility.

---

## 5. Live Prototype Verification (`vault/prototypes/cycle208_snapshot_probe.nim`)

Built and executed a real live Nim 2.4.4 prototype covering `BinWriter`/`BinReader`, Castagnoli CRC-32C, tagged chunks, full rigid + joint + `ContactCache.prev` + `PairEventTracker.prev` save/restore on a 10-body pyramid + 2-link hinge/distance pendulum scene:
- Stepped 30 frames -> saved snapshot -> diverged `wRest` by 40 frames -> restored frame 30 -> verified frame-31 contact event parity (`begin`/`persist`/`end`/`hit`) -> stepped 60 frames and compared `worldStateHash` against reference `wRef` AND 2-thread `stepParallel`.
- Verified all 5 negative corruption gates (`ceBadMagic`, `ceBadChecksum` on bit-flip, `ceBadChecksum` on truncation, `ceTruncated` on 5-byte header, `cePrecisionMismatch` with recomputed CRC).
- Audited 500 back-to-back `save + restore` cycles under `-d:release -d:nimAllocStats`:

| Profile | Precision | Snapshot Size | Post-Rollback 60-Frame Hash | Diverged Hash | Avg Save+Restore | Steady-State Allocs (500 cycles) |
| :--- | :--- | :---: | :---: | :---: | :---: | :---: |
| `--mm:arc -d:release` | `float64` | `12,023 B` | `0x13E1E03925C9C67A` (exact == ref == par) | `0xCFBB53C6ECF3985A` | `270.30 us` | `(allocCount: 0, deallocCount: 0)` |
| `--mm:arc -d:release` | `float32` | `6,619 B` | `0x3A528CDACA0ADE93` (exact == ref == par) | `0x1B87036B3F48821C` | `150.94 us` | `(allocCount: 0, deallocCount: 0)` |
| `--mm:orc -d:release` | `float64` | `12,023 B` | `0x13E1E03925C9C67A` (exact == ref == par) | `0xCFBB53C6ECF3985A` | `270.02 us` | `(allocCount: 0, deallocCount: 0)` |
| `--mm:orc -d:release` | `float32` | `6,619 B` | `0x3A528CDACA0ADE93` (exact == ref == par) | `0x1B87036B3F48821C` | `150.47 us` | `(allocCount: 0, deallocCount: 0)` |

*Note:* The prototype used bitwise CRC-32C; switching to a 256-entry lookup table in `universal-binary-codec-nim` will cut CRC overhead by ~6–8x in Slot 1.

---

## 6. Cycle 209 (Slot 1) Checklist

1. **Test Rapier #910 BVH edge case:** Prototype high-speed bodies with speculative contacts (`sep0 > 0`) + sleeping bodies + removed/recycled handles to determine whether `DynamicBvh3D` needs fat-AABB/node serialization (v1.3.0) or if deterministic BVH rebuild/update is 100% bit-exact everywhere.
2. **Design & prototype `universal-gen-arena-nim` v1.2.0 slot-table snapshot helpers:** Verify zero-alloc `GenSlotTable` save/restore preserves exact handle generations & FIFO `freeQueue` order across remove+add+rollback (ABA prevention).
3. **Design & benchmark `universal-binary-codec-nim` v1.0.0:** Implement 256-entry LUT CRC-32C, `BinWriter`/`BinReader`, NaN/Inf policy, and fuzz-test random bit flips & truncations across `f64`/`f32` x `ARC`/`ORC`.
4. **Scope subsystem chunks for Slice 53:** Audit exact fields of `sleepTrackers`, `staticMeshes`/`heightFields`/`compounds`, and active optional subsystems (`articulations`, `cosseratRods`, `mpmSystems`, `emSystem`, `aeroSystem`, `vehicleSystem`, `orbitalSystem`, `fractureSystem`) to freeze the exact Slice 53 chunk matrix in Slot 2.
