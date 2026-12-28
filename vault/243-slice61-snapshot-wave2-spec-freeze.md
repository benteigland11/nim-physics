# 243 — Slice 61 Spec Freeze: NPHY v2 Snapshot Coverage Wave 2 (ORBT / VEHI / FRAC)

**Cycle 242 · Slot 2 · Odd Hardening Track.** This spec is frozen for the **Build Slice 61** wake (Cycle 243).
Inputs: Note 241 (scope and field audit) and Note 242 (poison probe, 0 surprises in f64 and f32).
Code facts in this note were checked against `src/nim_physics/dynamics/snapshot.nim` at commit 26fc7a8.

## 1. Enum, mask and rank changes (snapshot.nim)
- Extend `SnapshotSubsystem` with `ssOrbital` (bit 5 → `ORBT`), `ssVehicle` (bit 6 → `VEHI`) and `ssFracture` (bit 7 → `FRAC`).
- `SubsystemMaskBits` (l.164, currently `0b11111'u32`) becomes a value **computed** from `high(SnapshotSubsystem)`: `(1'u32 shl (ord(high(SnapshotSubsystem)) + 1)) - 1`, which is 0xFF. Replace the stale comment "only bits 0..2" at l.1015.
- `tagRank`: `ORBT` 14, `VEHI` 15, `FRAC` 16. `NumChunkRanks` goes from 14 to 17. Add the tag constants `TagOrbt`, `TagVehi` and `TagFrac`.
- `coveredSubsystems`:
  - ORBT when `centrals.len > 0 or spacecraft.len > 0 or nbodyBodies.len > 0`, which mirrors the current `hasActiveOptionalSubsystem` test;
  - VEHI when `vehicles.len > 0 or soils.len > 0`;
  - FRAC when `enabled or bodies.len > 0`.
- Remove those three from `hasActiveOptionalSubsystem` and `activeOptionalSubsystems`. Articulations, MPM, EM and aero stay there and stay fail-loud.
- Add `SnapshotLimits` fields and `defaultSnapshotLimits` values:

| field | default |
|---|---|
| `maxOrbitalCentrals` | 64 |
| `maxSpacecraft` | 1_048_576 |
| `maxNBodyBodies` | 16_777_216 |
| `maxVehicles` | 65_536 |
| `maxWheelsPerVehicle` | 64 |
| `maxAxlesPerVehicle` | 32 |
| `maxSoils` | 1_048_576 |
| `maxBrittleBodies` | 1_048_576 |
| `maxPolyVertices` | 4096 (per polyhedron) |
| `maxPolyFaces` | 4096 (per polyhedron) |
| `maxFaceVerts` | 256 (per face, and must be ≥ 3) |
| `maxFractureEvents` | 1_048_576 |
| `maxChildHandlesPerEvent` | 65_536 |

All counts are read through the existing `rdCount(sr, d, limit, minRecordBytes)`, so an oversized count fails with `seLimitExceeded` before anything is allocated. Note 242 measured at most 20 vertices and 12 faces per polyhedron, so these caps are generous. They are kept at the same order as the existing caps.

## 2. Wire layouts (little-endian through `universal-binary-codec-nim`)
`F` = `putFloat` (sizeof T, finite-checked on read), `V` = 3×F, `H` = `wrBodyHandle` (8 B), `B` = bool u8, `E` = enum u8 (range-checked, error `seInvalidEnum`).

**ORBT** (only plain values, reset on restore)
```
F time; F nbodyG; F nbodyEps; F nbodyTheta; E nbodyMode; B nbodyUseQuadrupole
u32 nC  ; nC × { V pos; H body; V poleAxis; V omegaVec; F mu,rEq,j2,j3,j4; F atmoRefRadius,atmoRho0,atmoScaleHeight }
u32 nS  ; nS × { H body; B enableGravityGradient; F dragAreaCd;
                 B thr.active; V thr.dirLocal; F thr.dryMass,propellantMass,mdot,exhaustVel; B thr.scaleInertiaWithMass }
u32 nN  ; nN × H
```
- Validation (`seInconsistentState`): `central.body` must be `InvalidBodyHandle` or `snapAlive`; spacecraft `body` and every n-body member must be `snapAlive`.
- Apply: `swap(w.orbitalSystem, st.orbital)`, then clear `scratchPos/scratchAcc/scratchMass/scratchDenseIdx` (setLen 0) and set `bhTree` to its default. The probe showed all of these are derived. They regrow on the first step, and only that first step after a restore may allocate.

**VEHI**
```
F time
u32 nV ; nV × {
  H chassis; F wheelbase; F ctl.throttle,brake,handbrake,steerAngle,maxDriveTorque,maxBrakeTorque,maxHandbrakeTorque
  u32 nW ; nW × {                                   # configs and states written together; states.len must == wheels.len
    V hardpointLocal; V suspDirLocal; F restLength,minLength,radius,width,inertia,springK,bumpDamp,reboundDamp,bumpStopK,camberAngle
    40 × F PacejkaParams (declaration order: fz0 … cRoll); B clampEllipse
    B inContact; H groundBody; V contactPoint; V contactNormal
    F compression,compressionVel,suspForce,normalLoad,steerAngle,omega,spinAngle,transient.u,transient.v,fx,fy,mz,sinkage }
  u32 nA ; nA × { i32 leftWheel; i32 rightWheel; F antiRollK; E diffKind; F diffLockFactor,torsenBias; B steerEnabled;
                  F ackermannFactor,driveRatio,brakeRatio,handbrakeRatio } }
u32 nSoil ; nSoil × { H body; F kc,kPhi,n,c,phi,kShear,c1,c2,kappaExit }
```
- `groundDenseIdx` is **not on the wire** (Trap T4). On apply it is re-derived from `groundBody`: the dense index in the restored arena if the body is alive, otherwise -1.
- The derived-but-hashed outputs (`suspForce`, `normalLoad`, `fx/fy/mz`, `contact*`, `compressionVel`, `steerAngle`, `sinkage`) **are** written (T6), so `worldStateHash` matches immediately after a restore.
- Validation: `chassis` and soil `body` must be `snapAlive`. `groundBody` may be Invalid, or alive, or dead with `inContact = false`. Axle wheel indices must be in `[0, nW)` (`seInconsistentState`).

**FRAC**
```
B enabled; u64 nextSeed; u64 totalEvents
u32 nB ; nB × {
  H handle; i32 generation; i32 cooldownRemaining; B active
  desc: F impulseThreshold,fractureToughnessGc,density; i32 fragmentCount; E seedMode; F radialPower,radialFraction;
        V sliceNormal; F blastSpeed,staticBlastSpeed; i32 maxGeneration; F minFragmentMass,minFragmentVolume;
        i32 cooldownSteps; F skinInset; u64 seed; V anchorPlaneNormal; F anchorPlaneDist
  poly: u32 nVert ; nVert × V ; u32 nFace ; nFace × { u32 k (3 ≤ k ≤ maxFaceVerts) ; k × i32 idx } }
u32 nEv ; nEv × { H parentHandle; u32 nCh ; nCh × H; V impactPoint; V impactNormal;
                  F totalImpulse,availableEnergy,griffithEnergy,crackArea; i32 generation }
```
- Validation:
  - Each face index must be in `[0, nVert)`; otherwise `seInconsistentState` (Trap T2). The probe never saw a negative index.
  - `active` entries must have a `snapAlive` handle. Inactive entries and event handles are informational and are not checked for liveness; only the `gen != 0` sanity check applies.
  - `fragmentCount`, `maxGeneration`, `cooldownSteps` and `generation` must be ≥ 0, and `cooldownRemaining` ≥ 0 (`seInconsistentState`).
- Apply: swap, then reset `scratch` to its default (derived). `lastEvents` is restored so that `fractureEvents()` matches straight after the restore (T7).

## 3. `applySubsystems` semantics (unchanged rule, Note 227 / Trap T3)
- v2 with the bit set: swap in the staged value and rebuild derived fields as in §2.
- v2 with the bit clear, or v1 without sfPartial: reset to `initOrbitalSystem[T]()`, `VehicleSystem[T]()` and `initBrittleFractureSystem[T]()`.
- v1 with `sfPartial`: leave the subsystem untouched.
- The decode stays all-or-nothing: any error leaves `w` byte-identical.

## 4. Hash-gap fix (`fields/orbital.nim` `hashOrbitalSystem`, gate S61-5)
- Per central, also hash `body.index`, `body.gen`, `atmoRefRadius`, `atmoRho0` and `atmoScaleHeight`.
- Per spacecraft, also hash `thruster.scaleInertiaWithMass`.
- After the scalar n-body fields, hash every `nbodyBodies[i].index` and `.gen`.
- Fallout: `grep` of `tests/*.nim` found **no stored golden orbital hash constants**. Every hash check is a relative comparison (serial vs parallel, save vs restore), so nothing needs re-baselining. The build must re-run the slice52, slice53 and slice55 determinism tests to confirm.

## 5. Existing tests to amend (do not weaken; move cases from "fails loud" to "covered")
- `test_slice53_snapshot_rollback.nim` l.609–624: the guard blocks for vehicle, soil, n-body and fracture become covered blocks.
  - Assert that the name is no longer in `activeOptionalSubsystems` and that save returns `seOk` with the right mask bit.
  - The default-filled entries (invalid chassis, invalid n-body handle) must make **restore** fail with `seInconsistentState` and leave the destination world unchanged.
  - Keep the MPM, EM and aero guards.
- `test_slice57_snapshot_subsystems.nim` l.286–293: the "unknown mask bit" case currently sets `d2[16] = 32` (bit 5). Change it to bit 8 (`d2[17] = 1`) so it stays an unknown-bit case, and add bit 31.

## 6. Gates for the new `tests/test_slice61_snapshot_wave2.nim` (f64 and f32, end-to-end through `step()`)
- **S61-1 parity:** for each scene, step K, save, step N on the original, restore into (a) the same world and (b) a fresh `loadWorldBytes` world, step N, and require equal `worldStateHash` at every step plus an equal `fractureEvents` list. N = 120.
- **S61-2 adversarial sweep matrix:**
  - VEHI: save mid-air (dropped from 0.5 m), at the touchdown step (`inContact` edge), during hard braking at 25 m/s with handbrake, on soft soil (`registerBodySoil`, sinkage > 0), and with two cars.
  - ORBT: save mid-burn at propellant 100%, 50% and the final burn step; J2–J4 on; direct and Barnes–Hut; drag on.
  - FRAC: save before impact, at the impact step, during cooldown, after a generation-2 cascade (`maxGeneration` 2, lowered threshold), and with an anchored static wall.
- **S61-3 combined:** vehicle + fracture + PROP/MARN scene. The mask must equal `{ssMarine, ssPropulsion, ssVehicle, ssFracture}`. Saving twice gives identical bytes, and save → load → save gives identical bytes.
- **S61-4 fuzz:**
  - every truncation prefix of the ORBT/VEHI/FRAC chunks is rejected;
  - out-of-range face index, k < 3 and an axle index ≥ nW give `seInconsistentState`;
  - over-cap counts give `seLimitExceeded`;
  - NaN floats give `seNonFiniteValue`;
  - a bad enum gives `seInvalidEnum`;
  - mask bits 8 and 31 give `seBadFlags`;
  - a set bit without its chunk, or a chunk without its bit, is rejected as in wave 1;
  - after every rejected case the destination world must be unchanged.
- **S61-5 hash gap:** replacing an n-body member, doubling `atmoRho0`, or changing `central.body` now changes `worldStateHash` at t0. Positive control: the unchanged copy keeps the same hash.
- **S61-6 still fail-loud:** articulation, MPM, EM and aero scenes still return `seUnsupportedActiveSubsystem`. With `allowPartial` they set sfPartial and still carry the ORBT/VEHI/FRAC chunks.
- **S61-7 back-compat:** rigid-only worlds still write v1 byte-identically, and the wave-1, PROP and WAVE tests stay green. Snapshot bytes from the current build that use only bits 0–4 must still load: mask bits 5–7 are clear, so the three new subsystems are reset.
- **S61-8 alloc and cost:** with `-d:nimAllocStats`, after one warm step following a restore, 30 steps make zero allocations. Save and restore each cost ≤ 10% of a step for the S61-1 scenes (reported, not asserted, if timing is noisy).

## 7. Example and benchmark
- New `examples/snapshot_rollback_vehicle.nim`: a car on soil approaching a brittle wall. Save before impact, run, roll back, replay, and print a hash match plus the fragment count. Add it to the `nimble examples` list.
- `benchmarks/bench_suite.nim`: next to `snapshot_save_restore_<n>` (l.1951), add `snapshot_wave2_save_restore` (vehicle + orbit + fracture scene) reporting bytes, save time and restore time, and fail with `HASH MISMATCH` as the existing row does.

## 8. Cartograph
- **Reuse:** `universal-binary-codec-nim` (BinWriter/Reader, chunk envelopes, CRC-32C, count caps) and `universal-gen-arena-nim` (`snapAlive` via the slot snapshot). Payload types come from `universal-vehicle-tire3d-nim` (Pacejka, Soil, TireTransientState) and `universal-convex-fracture3d-nim` (`CfConvexPolyhedron`). The encoders stay in `snapshot.nim` so those widgets stay serialization-free.
- **Extraction decision:**
  - The only nested variable-length pattern is FRAC's polyhedron faces (seq of seq[int32]). It appears once, so the codec v1.1.0 bulk-helper extraction stays **deferred** (bar: three or more repetitions).
  - Possible build-time extraction, to judge on the finished code: a generic `Vec3` and Pacejka field-list encoder is project-specific, not a widget.
  - Record this as "searched, reused, nothing new extracted, with reason".

## 9. Build order (Cycle 243)
1. Do §1 enum, mask, ranks and limits, plus the hash fix (§4).
2. Write the ORBT encode/decode/apply, then VEHI, then FRAC.
3. Make the test amendments in §5.
4. Write the new S61 test file (§6).
5. Add the example and the benchmark row.
6. Run the parallel `nimble test`, `nimble examples`, the `nimble install` + external import gate, and `cartograph validate` for any touched widget (none expected).
7. Write Note 244 and update the vault, `builds_completed` and cycle.
