# 251 — Slice 63 Spec Freeze: NPHY v2 Snapshot Wave 3 (ARTI / EMAG / AERO) + Named Wind Registry

**Cycle 250 · Slot 2 · Odd Hardening Track (Build Slice 63, Cycles 248–251) — SPEC FROZEN**

Inputs: Note 249 (scope, traps T1–T7, citations) and Note 250 (poison probe with 0 surprises, fExt is state, hash gap, registry prototype). Everything below was checked against source this cycle.

## 1. Pre-checks done this cycle
- **No stored golden world hashes.** `grep` over `tests/` found no `worldStateHash == 0x…` literals. The only 64-bit hex literals are RNG and mixing constants (`test_simd_and_thin_shell_ccd.nim:243–246`, `test_slice33…:406–448`). Extending `hashArticulation`, `hashAeroSystem` and `hashEmSystem` is therefore safe, with the same reasoning as the Slice 61 orbital fix.
- **The second `{.nimcall.}` callback is `PhysicsWorld.pairFrictionOverride`** (`world.nim:216`) plus `pairFrictionUserPtr`. NPHY already leaves it alone: it is not serialized and restore keeps the target world's value. That is the Jolt "configuration is the user's" precedent. It is world config outside any subsystem chunk, so it needs no registry. **Decision:** the registry stays private to aero (Option R, Note 249 §3). No widget is extracted with only one user. Logged as OQ-S63-4: generalize to `NamedFnRegistry[F]` when a second subsystem-held callback appears.
- **Destroyed articulations stay in `w.articulations`** with `alive = false` (`destroyArticulation`, `world.nim:3197`). Handles index the seq by position. Step loops skip `not alive` (`world.nim:3281, 3298, 3415, 3500`). The `worldStateHash` loop (`world.nim:7103`) hashes every entry, so **dead entries are serialized in full**, not as tombstones. Otherwise restore would change the hash and the handle indices.
- **Error enum:** append `seWindNotRegistered` after `seEmptyCheckpoint`. Appending keeps the existing ordinals stable.

## 2. Wire format changes
- `SnapshotSubsystem` adds `ssArticulations` (bit 8 → `ARTI`), `ssElectromagnetics` (bit 9 → `EMAG`) and `ssAero` (bit 10 → `AERO`).
- `SubsystemMaskBits` is computed from the enum as 0x7FF. `NumChunkRanks` = 20, and `tagRank` gets ARTI 17, EMAG 18, AERO 19.
- The header and chunk-order rules are unchanged. v1 rigid-only streams stay byte-identical.

### 2.1 ARTI payload (all T little-endian via `universal-binary-codec-nim`)
```
u32 artGenCounter
u32 nArt                                  (≤ maxArticulations)
per articulation:
  u32 handle.index (must == position), u32 handle.gen
  u8 alive, u8 floatingBase
  u32 nLinks                              (≤ maxArtLinks; alive ⇒ ≥ 1)
  per link: i32 parent (−1 only at idx 0; else 0 ≤ parent < idx), u8 jointKind (≤ ajSpherical),
            axis T3, xTree.E T9 + xTree.r T3, mass, com T3, inertiaCom T9,
            armature, damping, stiffness, targetPos,
            limit: u8 enabled, lower, upper, swingLimitY, swingLimitZ, twistLower, twistUpper, baumgarte,
            u8 hasCollider, shape (existing ConvexShape codec), colliderOffset (existing Transform codec),
            friction, restitution, u8 selfCollide
  basePos T3, baseRot T4, baseVel.ang T3, baseVel.lin T3
  u32 nQ, q[nQ]; u32 nV, dq[nV], tau[nV]   (nQ/nV must equal the sums over links: 1/1 rev/pris, 4/3 sph, 0/0 fixed; ≤ maxArtCoords)
  fExt[nLinks] × (ang T3, lin T3)
```
- **Rebuild order (bit-exact):**
  1. `var a = initArticulation(floatingBase, basePos, baseRot)`. `initArticulation` normalizes `baseRot`, so assign `a.baseRot` the raw decoded value again afterwards.
  2. `addLink` for each decoded def. This recomputes `linkInertia`, `qTree`, offsets and scratch exactly as the original did.
  3. `finalizeArticulation`.
  4. Overwrite `q`, `dq`, `tau`, `fExt`, `baseVel`, `handle` and `alive`.
  5. `forwardKinematics` (T5, insurance).
- `curStamp` and `impStamp` are not serialized (Note 250 §3.2). After a restore, `w.scratch.artDdq` is grown to the max nV.
- **Validation:**
  - Every non-finite value gives `seNonFiniteValue`.
  - Bad enum or bool values give `seInvalidEnum` or `seInvalidBool`.
  - Any of these gives `seInconsistentState`: index ≠ position, `gen == 0` or `gen ≥ artGenCounter` for an alive entry, alive with 0 links, a parent-order violation, an nQ/nV mismatch.
  - The `q` slots of spherical joints are restored bit-exact (no renormalization).

### 2.2 EMAG payload
```
cfg: globalDipoleSoftening T, u8 enableDipoleDipole, u8 enableCoilReactions, wakeAccelThreshold T, wakeAngAccelThreshold T, speedOfLight T
uniformB T3, uniformE T3
u32 nDip  × {BodyHandle, momentLocal T3, softening T, u8 active}
u32 nCond × {BodyHandle, sigma T, radius T, u8 active, …all remaining EmConductingSphere fields}
u32 nSheet× {BodyHandle, localPoint T3, localNormal T3, v0 T, softening T, u8 active}
u32 nLoop × {BodyHandle, localCenter T3, localAxis T3, radius T, current T, u8 active}
u32 nSeg  × {BodyHandle, localP0 T3, localP1 T3, current T, coreRadius T, u8 active}
u32 nPart × {pos T3, vel T3, qOverM T, u8 pusher (≤ epHigueraCary), u8 active}
```
- The build enumerates every field of each item type from `electromagnetics.nim:23–66`, so no field is skipped.
- Item counts are each ≤ `maxEmItemsPerKind`, and `nPart` ≤ `maxEmParticles`.
- Body handles: `InvalidBodyHandle` is allowed for loops and segments (a fixed coil). Every other handle must resolve in the staged arena, or decode fails with `seInconsistentState`.
- Scratch is rebuilt (cleared).

### 2.3 AERO payload
```
u8 rhoMode, rho T, groundY T, time T, u32 windId, u8 windWasAnonymous
u32 nAtt (≤ maxAeroAttachments) × {
  u8 kind, BodyHandle, u8 active,
  span, chord, incidence, dihedral, controlDeflection T, u32 nStrips (≤ maxWagnerStrips),
  polar (all AirfoilPolar scalars), tailArm, tailArea, tailIncidence, tailSlope T, u8 wagner, u8 groundEffect,
  u32 nWag, wagY1[nWag], wagY2[nWag]  (nWag ∈ {0, nStrips}; wagner ⇒ nWag == nStrips),
  rotor (all RotorSpec scalars incl. polar; nRadial·nAzimuth ≤ maxRotorGrid, each ≥ 1),
  omega T, hubOffset T3, shaftAxis T3, lastVi, lastThrust, lastTorque T,
  radius T, u8 magnus }
```
- Every attachment's `body` must resolve in the staged arena, or decode fails with `seInconsistentState`. The Slice 53 default-filled guard case relies on this.
- The scratch seqs are resized to nAtt and reset.

### 2.4 Wind registry API (in `fields/aerodynamics.nim` + the `world.nim` wrapper)
- `AeroSystem` gains `windId: uint32` (0 = anonymous).
- `PhysicsWorld` gains a private `windRegistry: seq[tuple[id: uint32; name: string; fn: AeroWindFn[T]]]`. It is not serialized and is not hashed.
- `proc registerWind*[T](w: var PhysicsWorld[T]; name: string; fn: AeroWindFn[T]): uint32`
  - Raises `ValueError` on an empty name, on id 0, or on an FNV-1a collision with a different name.
  - Re-registering the same name replaces fn and also rebinds `aeroSystem.wind` if its `windId` matches.
- `proc setWindByName*[T](w: var PhysicsWorld[T]; name: string; ctx: pointer = nil)` raises `KeyError` if the name is unregistered.
- `proc clearWind*[T](w: var PhysicsWorld[T])` sets wind, ctx and windId to nil, nil and 0.
- The existing `setWind(sys, fn, ctx)` is unchanged except that it sets `windId = 0`.
- **Save rules:**
  - `wind == nil`: `windId = 0`, `windWasAnonymous = 0`.
  - Registered: `windId` is written.
  - Anonymous (`wind != nil`, `windId == 0`): `hasActiveOptionalSubsystem` is true, so strict save returns `seUnsupportedActiveSubsystem`. `allowPartial` writes AERO with `windId = 0` and `windWasAnonymous = 1`, and sets `sfPartial`.
- **Restore rules:**
  - `windId == 0` leaves wind and ctx nil.
  - Otherwise look the id up in the target world's registry. If found, bind fn and **keep the target's current `windCtx`**. If not found, return `seWindNotRegistered` before any mutation (atomic: decode into the stage, then commit).
- `hashAeroSystem` hashes `windId`, never the pointer. This is checked at stage time, before `staticRefsSatisfied`.

### 2.5 Coverage predicates
- `coveredSubsystems` adds `ssArticulations` when `articulations.len > 0`, `ssElectromagnetics` when `emSystem.isActive()`, and `ssAero` when `attachments.len > 0 or wind != nil`.
- `activeOptionalSubsystems` / `hasActiveOptionalSubsystem` keep `mpmSystems` (wave 4) and add the anonymous-wind case as `"aeroSystem(anonymous wind)"`.
- **v2 restore:** a covered subsystem whose bit is clear is **reset** to its init value (`articulations = @[]`, `artGenCounter = 1`, `initEmSystem`, `initAeroSystem` with the target registry kept). This matches the existing wave-1/2 rule.

## 3. Hash-gap fixes (changes hash values; no golden literals exist)
- `hashArticulation` appends handle (index, gen), tau, fExt and per-link config: parent, jointKind, axis, xTree, mass, com, inertiaCom, armature, damping, stiffness, targetPos, the limit fields, collider flag, shape kind and dims, offset, friction, restitution and selfCollide.
- `hashAeroSystem` appends windId and, per attachment: body (index, gen), span, chord, nStrips, polar scalars, tail params, the wagner and groundEffect flags, RotorSpec scalars, hubOffset, shaftAxis and magnus.
- `hashEmSystem` appends the 6 `cfg` fields.

## 4. Test amendments (amend, never weaken; Slice 61 precedent)
- **`test_slice53_snapshot_rollback.nim` S53-8 (lines 593–608):**
  - The articulations, emSystem and aeroSystem guard blocks become covered blocks.
  - A default articulation (alive = false, 0 links, gen 0) saves with bit 8 and **restores `seOk`**: dead entries skip the gen and link checks.
  - EM with only `uniformB` saves and restores `seOk` (bit 9).
  - A default aero attachment (invalid body) saves with bit 10, and restore gives `seInconsistentState` with the destination unchanged.
  - A new guard block: anonymous `setWind` still gives `seUnsupportedActiveSubsystem`, and `allowPartial` sets sfPartial.
  - The mpmSystems guard is kept.
- **`test_slice57_snapshot_subsystems.nim` (lines 291–295) and `test_slice61_snapshot_wave2.nim` (line 560):**
  - The "unknown mask bit 8" cases move to **bit 12** (`d[17] = 0x10`), skipping bit 11 so wave 4 (MPM) doesn't have to amend them again.
  - The bit-31 cases are kept.

## 5. Final gates — new file `tests/test_slice63_snapshot_wave3.nim` (f64 and f32 for every gate)
- **S63-1 ARTI rollback:** the Note 250 ARTI scene (floating 7-link chain + PD arm with tau, boxes, ground). Save at step 120, run to 240, restore, rerun 121..240. `worldStateHash` equal at **every** step (0 mismatches). Cross-world restore into a fresh `initWorld` with the same cfg gives an equal hash at t0 and after 60 steps.
- **S63-1b Hash gap closed:** worlds differing only in arm `tau`, in `fExt`, or in one link's `stiffness` hash **differently at t0**. Each of the three cases is checked separately.
- **S63-2 EMAG rollback:** the Note 250 EM scene. Same per-step parity, plus a cross-world check.
- **S63-3 AERO rollback:** the Note 250 AERO scene with `registerWind("gust", gust[T])` + `setWindByName("gust")`. Same per-step parity. Cross-world restore into a fresh world that registered "gust" (with a different ctx pointer) gives equal hashes over 60 steps.
- **S63-4 Wind registry errors:**
  - Unregistered id → `seWindNotRegistered`, and the destination's `worldStateHash` and byte image (`saveWorldBytes`) are unchanged.
  - Anonymous wind with strict save → `seUnsupportedActiveSubsystem`.
  - Anonymous wind with allowPartial → sfPartial set, and after restore `wind == nil`.
  - `registerWind("costarring")` then `registerWind("liquid")` raises `ValueError` (FNV-1a-32 collision, 1582148253).
  - Re-registering the same name rebinds the active wind.
- **S63-5 Adversarial sweep + fuzz:**
  - The sweep covers articulation link counts {1, 4, 16, 64} (chains), link mass ratios {1, 100, 1e4}, dt {1/60, 1/240}, EM particles {0, 1, 1024}, and aero attachments {1, 8, 32}.
  - Each case does save → step 30 → restore → step 30, and must match the uninterrupted trace. **0 parity mismatches.**
  - Decode fuzz on each of ARTI/EMAG/AERO:
    - Every truncation length of each chunk gives an error and no crash.
    - 512 seeded single-bit flips give no crash; every error is in the declared set.
    - Targeted rejects, each with its exact code: parent ≥ idx, nQ mismatch, gen ≥ artGenCounter, a NaN q, a bad jointKind, a bad pusher, nWag ≠ nStrips with wagner, `nRadial = 0`, and an over-limit nLinks.
- **S63-6 Mask and legacy:**
  - A rigid-only v1 stream stays byte-identical.
  - Slice 57, 61 and 62 v2 fixtures still restore.
  - An unknown bit 12 or bit 31 gives `seBadFlags`.
  - A bit set without its chunk, or a chunk without its bit, gives `seMissingChunk` or `seBadChunkLayout` (the existing rule).
  - Destroyed articulations round-trip: after restore, `getArticulationIdx(oldHandle) == -1`, and a new `addArticulation` gets `gen = artGenCounter` from the stream.
- **S63-7 End-to-end `step()` mixed scene:** ragdoll + dipoles + rotor with a registered wind + Cosserat rod + vehicle, through `PhysicsWorld.step`, with a rollback every 30 steps for 600 steps. Hash trace equal to the uninterrupted run, also under a 4-thread `ForkJoinPool`.
- **S63-8 Cost and allocs:**
  - nimAllocStats audit with a warm checkpoint: 0 allocs on save/restore. If ARTI decode cannot reach 0 because `addLink` grows seqs, record the honest count and open an OQ rather than weakening.
  - Report save/restore cost as a % of step (the Slice 61 ≤ 10% target, reported honestly).
- **Deliverables:**
  - Bench row `snapshot_wave3_save_restore` (bytes, µs f64/f32).
  - Example `examples/snapshot_rollback_ragdoll.nim`, registered in `nimble examples`.
  - README snapshot coverage line updated (11 of 12 optional subsystems; MPM pending).

## 6. Limits (`SnapshotLimits` additions, defaults)
`maxArticulations` 4096 · `maxArtLinks` 1024 · `maxArtCoords` 4096 · `maxEmItemsPerKind` 65536 · `maxEmParticles` 1 shl 20 · `maxAeroAttachments` 65536 · `maxWagnerStrips` 4096 · `maxRotorGrid` 1 shl 16.

## 7. Cartograph (build wake)
- **Reuse:** `universal-binary-codec-nim` (writer/reader, CRC32C, chunk tags) and `universal-fp-state-hash-nim` (hashing, FNV-1a), both already imported.
- Search the library again at build time for any new registry or serialization widget before writing code.
- **No extraction this slice.** The registry has one user (OQ-S63-4). The chunk codecs are engine-specific. Codec extraction failed its gate in Slice 57 (save/restore ≤ 1.24% of step), and nothing has changed since.
- Never edit `.cartograph/library/`.

## 8. Build checklist (Cycle 251)
1. Enum, mask, ranks, limits and error value.
2. The registry API plus the `windId` field.
3. Encoders and decoders ARTI/EMAG/AERO plus stage and commit, with the rebuild order in §2.1.
4. Predicates and v2 reset rules.
5. The hash-gap fixes.
6. Amend the slice53/57/61 tests.
7. The new `test_slice63` gates S63-1..8.
8. Bench, example and README.
9. Full parallel `nimble test`, `nimble examples`, `nimble verify_pkg`.
10. Vault Note 252, then commit.
