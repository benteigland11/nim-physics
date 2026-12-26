# Note 210 — Build Slice 53 Research & Live Probes (Cycle 209, Slot 1): Rapier #910 BVH Proof, `GenSlotTable` v1.2.0, Slicing-by-4 CRC-32C & Subsystem Audit

**Track:** Odd Hardening, Usability, Performance & External Validation Track (Cycles 208–211 -> Build Slice 53)  
**Date:** 2026-12-26 (Cycle 209, Slot 1)  
**Status:** All 4 Slot 1 research questions resolved with live Nim 2.4.4 probes (`f64`/`f32` x `ARC`/`ORC`, `-d:release`, `-d:nimAllocStats`)

---

## 1. Rapier #910 BVH Fat-AABB Rollback Investigation (Proof + Adversarial Sweep)

Following `dimforge/rapier#910` (where omitting broadphase BVH state caused post-rollback non-determinism), we audited `src/nim_physics/dynamics/world.nim` and `cg/universal_dynamic_bvh3d_nim/src/dynamic_bvh3d_lib.nim` and ran two live probes (`vault/prototypes/cycle209_slot1_probes.nim` and `vault/prototypes/cycle209_rapier910_adversarial.nim`):

### Code-Level Architectural Proof
1. **Broadphase (`world.nim` L1555–1572, `refreshBroadphase`):** Before `w.bvh.queryPairs`, every awake dynamic body computes `ab = computeBodyAabb(i)` expanded by `speculativeMargin`, merges `ab + linVel * dt`, and calls `w.bvh.update(proxy, ab, disp)`. `queryPairs` sorts pairs canonically (`radixSort`) and narrowphase filters strictly by exact `speculativeMargin` distance. Any pair within `speculativeMargin` is guaranteed inside `ab <= fatBounds`; any extra fat-AABB overlap beyond `speculativeMargin` yields 0 contacts.
2. **CCD (`world.nim` L2322–2346, `runCcd`):** `ccdTriggered` depends solely on `ccdEnabled` and `dispLen + rAxis * thetaLen > 0.5 * innerR` (independent of `fatBounds`). `ccdFastDyn` (`not contains(w.bvh.fatBounds(pid), swept)`) is a soundness fallback for the union `bvh.queryAabb(abA) U {ib in ccdFastDyn : overlaps(abA, swept[ib])}`, which is sorted and deduplicated canonically.

### Live Verification Results
- **Scene 1 (High-speed CCD `30 m/s` + speculative `14 m/s` vs 3-box stack & `0.1 m` thin wall, rollback frame 30 -> 12 -> step 38 frames to frame 50):**
  - `f64` (`ARC == ORC`): `ref = 0x7CDD86E3F1B075D2`: Strategy 1 (naive `update(..., zeroVec3)`, `fatDiffs=4`) **MATCH**, Strategy 2 (tight rebuild, `fatDiffs=2`) **MATCH**, Strategy 3 (exact BVH, `fatDiffs=0`) **MATCH**.
  - `f32` (`ARC == ORC`): `ref = 0xC52E417252570B2E`: all 3 strategies **MATCH**.
- **Scene 2 (Adversarial 48-case sweep: `v in {6, 10, 15, 22, 30, 45} m/s` x 8 sub-frame offsets, `speculativeMargin = 0.25 m`, `r = 0.06 m`, `ccdEnabled = true`, `0.08 m` thin wall):**
  - `f64`: `48/48` naive **0 divergences**, `48/48` tight rebuild **0 divergences**.
  - `f32`: `48/48` naive **0 divergences**, `48/48` tight rebuild **0 divergences**.

### Actionable Finding for `universal-dynamic-bvh3d-nim` v1.3.0
`DynamicBvh3D` currently has **no `clear()` proc**, so rebuilding `w.bvh` after body creation/removal between snapshot and rollback requires `initDynamicBvh` (which allocates a new `nodes` seq). Upgrading `universal-dynamic-bvh3d-nim` to **v1.3.0** with:
- `clear*[T](tree: var DynamicBvh3D[T])` — resets `root = NullNode`, `nodeCount = 0`, `leafCount = 0`, and relinks existing `nodes` capacity into `freeList = 0` with **0 heap allocations**.
- `insertFat*[T](tree: var DynamicBvh3D[T]; itemId: int32; fatBounds: Aabb3[T]; doRotate: bool = true): ProxyId` — optional exact fat-AABB insertion for validating-recorder use cases.

This guarantees both **0 steady-state allocs** across create/remove/rollback AND **byte-for-byte idempotent `save -> restore -> save`** (since `proxyId` and transient fat AABBs are excluded from the wire format and rebuilt deterministically).

---

## 2. `universal-gen-arena-nim` v1.2.0: Zero-Alloc `GenSlotTable` Snapshot & Validation

`GenSlotTable` (`cg/universal_gen_arena_nim/src/gen_arena_lib.nim`) keeps `slots`, `freeQueue`, `freeHead`, and `denseToSlot` private. For create/destroy-safe rollback without ABA bugs, we designed and prototyped a minimal v1.2.0 snapshot API:

- `SlotEntrySnapshot* = object { gen*: uint32; denseIdx*: int32 }`
- `GenSlotTableSnapshot* = object { slots*: seq[SlotEntrySnapshot]; freeQueue*: seq[uint32]; freeHead*: int; denseToSlot*: seq[uint32] }`
- `GenSlotTableError* = enum { gseOk, gseZeroGen, gseDenseIdxOutOfRange, gseDenseToSlotOutOfRange, gseBijectionBroken, gseFreeHeadInvalid, gseFreeSlotOutOfRange, gseFreeSlotAlive, gseDuplicateFreeSlot }`
- `saveSnapshot*(t: GenSlotTable; dst: var GenSlotTableSnapshot)` — copies `slots` and `denseToSlot` in-place and compacts `freeQueue[freeHead .. ^1]` with `freeHead = 0`.
- `validateSnapshot*(s: GenSlotTableSnapshot; seenScratch: var seq[uint8]): GenSlotTableError` — validates `denseToSlot` range first, then `slots` range + `gen != 0` + full `slots[s].denseIdx == d <=> denseToSlot[d] == s` bijection, then `freeHead` + dead/unique `freeQueue` entries.
- `restoreSnapshot*(t: var GenSlotTable; s: GenSlotTableSnapshot; seenScratch: var seq[uint8]): GenSlotTableError` — validates before mutating `t` (atomic on error).

### Live Verification (`vault/prototypes/cycle209_slot1_probes.nim`)
- **FIFO Handle Replay:** After freeing slots `2, 5, 7`, recycling slot `2 (gen=2)`, snapshotting, mutating post-snapshot, and restoring, the next `allocSlot` returned the exact same `GenHandle` as the original run.
- **Corruption Gate:** **8/8** malformed snapshot classes rejected with exact error codes (`gseZeroGen`, `gseDenseIdxOutOfRange`, `gseDenseToSlotOutOfRange`, `gseBijectionBroken`, `gseFreeHeadInvalid`, `gseFreeSlotOutOfRange`, `gseFreeSlotAlive`, `gseDuplicateFreeSlot`).
- **Zero-Allocation Gate (`-d:nimAllocStats`):** 1,000 consecutive `saveSnapshot + restoreSnapshot` cycles measured **`(allocCount: 0, deallocCount: 0)`** on both **ARC** and **ORC**.

---

## 3. `universal-binary-codec-nim` v1.0.0: Slicing-by-4 CRC-32C Benchmark & 20,000-Case Fuzz

We implemented and benchmarked three pure-Nim Castagnoli CRC-32C variants (polynomial `0x82F63B78`, RFC 3720 / iSCSI) in `-d:release` (Nim 2.4.4, ARC & ORC):

- **RFC 3720 Standard Vector (`"123456789"`):** `0xE3069283` PASS across bitwise, LUT-256, Slicing-by-4, and incremental `crc32cUpdate`; empty input `0x00000000` PASS.

| Buffer Size | Bitwise (MB/s) | LUT-256 (MB/s) | Slicing-by-4 (MB/s) | Speedup vs Bitwise |
| :--- | ---: | ---: | ---: | ---: |
| 1 KB (ARC / ORC) | 91.5 / 91.3 | 387.4 / 386.4 | **1,103.5 / 1,102.8** | **12.1x** |
| 64 KB (ARC / ORC) | 91.3 / 91.2 | 380.0 / 379.1 | **1,092.9 / 1,091.2** | **12.0x** |
| 1 MB (ARC / ORC) | 91.1 / 91.2 | 376.6 / 379.1 | **1,087.3 / 1,090.9** | **11.9x** |

**Decision:** Ship **Slicing-by-4** (4 KB compile-time table, zero C/SIMD dependencies, **~1.09 GB/s** portable throughput — a 64 KB world snapshot hashes in **~58 us**) as the default `crc32c` in `universal-binary-codec-nim` v1.0.0.

### 20,000-Case Adversarial Fuzz Gate
Fuzzed `BinWriter` / `BinReader` + tagged chunk container across **20,000** mutated streams (random truncations, single-bit flips, CRC-recomputed `0x7FFFFFFF` length-prefix bombs, CRC-recomputed NaN/Inf floats, random garbage, bad version/magic):
- **Result:** `rejected = 20,000 / 20,000`, `accepted = 0`, **0 panics, 0 OOMs** on both ARC and ORC.
- `-0.0` canonicalized to `+0.0` (`0x0000000000000000`) on both write and read.

---

## 4. `PhysicsWorld[T]` Field & Optional Subsystem Chunk Audit (Slice 53 Scope)

Audited every field of `PhysicsWorld[T]` (`src/nim_physics/dynamics/world.nim` L183–211):

| Category | Fields | Chunk Tag | Slice 53 Disposition |
| :--- | :--- | :--- | :--- |
| **Core Config** | `cfg`, `sleepCfg` | `WCFG` | **Included (Tier 1 & Tier 2)** |
| **Core Arena** | `arena` (`table` via `universal-gen-arena-nim` v1.2.0, `states`, `sims`, `metas`) | `AREN` | **Included (Tier 1 & Tier 2)** |
| **Core Sleep** | `sleepTrackers` (currently private in `world.nim` L194 -> export accessor) | `SLEP` | **Included (Tier 1 & Tier 2)** |
| **Core Cache** | `cache.prev` (`curr`/`cursor` reset on restore) | `CACH` | **Included (Tier 1 & Tier 2)** |
| **Core Joints** | `joints`, `lastBrokenJoints` | `JNT1` | **Included (Tier 1 & Tier 2)** |
| **Core Events** | `pairEventTracker.prev`, `lastContactEvents`, `lastActiveContacts` | `PEVT` | **Included (Tier 1 & Tier 2)** |
| **Core BVH** | `bvh` | *(derived)* | **Rebuilt deterministically via `DynamicBvh3D.clear()` + `insert()` (0 allocs)** |
| **Static Geo** | `staticMeshes`, `heightFields`, `compounds` | `MESH`, `HFLD`, `COMP` | **Included (Tier 2 default; optional flag `sfStaticGeometry` in Tier 1)** |
| **Transient** | `scratch`, `lastIslands`, `lastColors` | *(transient)* | **Not serialized; cleared/preserved capacity on restore** |
| **Callbacks** | `pairFrictionOverride`, `pairFrictionUserPtr` | *(non-serializable)* | **Preserved on in-place restore; `nil` on fresh `loadWorldBytes`** |
| **Optional Subsystems** | `articulations`, `cosseratRods`, `mpmSystems`, `emSystem`, `aeroSystem` (has `wind` proc ptr), `vehicleSystem`, `orbitalSystem`, `fractureSystem` | *(future `ART1`..`FRC1`)* | **Honest guard:** if any optional subsystem is active and `allowPartial == false`, `saveWorldBytes`/`saveCheckpoint` returns `seUnsupportedActiveSubsystem` instead of silently dropping state. Forward-compatible chunk skipper allows adding subsystem chunks later without bumping `"NPHY"` v1. |

---

## 5. Cartograph Plan Frozen for Slot 2 Spec

1. **NEW Widget:** `universal-binary-codec-nim` v1.0.0 (Slicing-by-4 CRC-32C, LE canonical `BinWriter`/`BinReader`, backpatched tagged chunks, allocation caps, non-raising `BinCodecError`). Advances Gate 4 ledger **`45/45 -> 46/46 = 100.0% live`**.
2. **Upgrade:** `universal-gen-arena-nim` v1.1.0 -> **v1.2.0** (`GenSlotTableSnapshot`, `saveSnapshot`, `validateSnapshot`, `restoreSnapshot`).
3. **Upgrade:** `universal-dynamic-bvh3d-nim` v1.2.0 -> **v1.3.0** (zero-alloc `clear`, `insertFat`).
4. **Next (Cycle 210, Slot 2):** Freeze exact `src/nim_physics/dynamics/snapshot.nim` public API, `"NPHY"` v1 binary wire schema (every chunk field & byte layout), `world.nim` minimal `sleepTrackers` accessor, `nim_physics.nim` re-exports, and full 9-gate end-to-end + adversarial test plan for Build Slice 53.
