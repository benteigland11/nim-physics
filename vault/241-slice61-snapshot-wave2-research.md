# 241 — Slice 61 Research: Snapshot Coverage Wave 2 (orbital, vehicles, brittle fracture)

**Cycle 240 · Slot 0 · Odd Hardening Track (Build Slice 61, Cycles 240–243)**

## 1. Why this question
Build Slice 59 (parallel `nimble test`, Ben's 2026-12-27 priority) shipped in Cycle 235, so Slice 61 goes back to the hardening backlog. Backlog item 6 (snapshot coverage) is the only open item. After Slices 57, 58 and 60, five subsystems are covered (ROD1, MARN, MOOR, PROP, WAVE). Seven are still not covered, and each still makes `saveCheckpoint`/`saveWorldBytes` return `seUnsupportedActiveSubsystem`. These are `articulations`, `mpmSystems`, `emSystem`, `aeroSystem`, `vehicleSystem`, `orbitalSystem` and `fractureSystem`. The list comes from `activeOptionalSubsystems` / `hasActiveOptionalSubsystem` in `src/nim_physics/dynamics/snapshot.nim`. Rollback, replay and save games therefore still fail for vehicle, spacecraft and destructible scenes.

## 2. Wave 2 scope proposal: the three smallest all-value subsystems
I read the source of each candidate (Cycle 240):

| Subsystem | Source | LOC | Closures? | Variable-size data |
|---|---|---|---|---|
| `orbitalSystem` | `fields/orbital.nim` | 207 | none | centrals, spacecraft, nbodyBodies seqs |
| `vehicleSystem` | `dynamics/vehicle.nim` | 129 | none | vehicles × wheels/states/axles, soils |
| `fractureSystem` | `fracture/brittle_fracture.nim` | 147 | none | bodies × `CfConvexPolyhedron` (vertices + faces of int32 seqs), events × childHandles |
| articulations | `dynamics/articulation.nim` | 1290 | (not audited) | deferred to wave 3 |
| aero | — | — | **`wind` is a proc** | needs the callback-registry design (open) |
| MPM / EM | — | large grids | — | deferred to wave 3 / 4 |

**Proposal:** wave 2 = **ORBT (mask bit 5), VEHI (bit 6), FRAC (bit 7)**. Wave 1 used chunk ranks 9–11, PROP took 12 and WAVE took 13, so these get **ranks 14, 15 and 16**. Articulations, MPM, EM and aero stay unsupported and keep the loud `seUnsupportedActiveSubsystem` / `sfPartial` path.

## 3. State vs config vs derived (first pass, to be confirmed by the Slot 1 poison probe)
Following Note 226's method, all three are serialized in full (config + state). Derived scratch is rebuilt. Hashed outputs are kept so that a restored world hashes identically right away.

- **ORBT** (`OrbitalSystem[T]`)
  - *State:* `time`, `thruster.propellantMass` (decreases while burning), `thruster.active`, and central `pos` when `body == InvalidBodyHandle` (a fixed center).
  - *Config:* central `body/poleAxis/omegaVec/mu/rEq/j2/j3/j4/atmoRefRadius/atmoRho0/atmoScaleHeight`; spacecraft `body/enableGravityGradient/dragAreaCd`, thruster `dirLocal/dryMass/mdot/exhaustVel/scaleInertiaWithMass`; `nbodyBodies` (handles), `nbodyG/Eps/Theta/Mode/UseQuadrupole`.
  - *Derived (not serialized):* `scratchPos/scratchAcc/scratchMass/scratchDenseIdx`, `bhTree`.
  - **Hash gap found:** `hashOrbitalSystem` (orbital.nim:174) hashes `nbodyBodies.len` but not the handles. It also skips central `body` and the atmosphere params. A world with swapped n-body membership could hash the same. The build should add these fields, and that changes the hash. List it as an S61 gate.
- **VEHI** (`VehicleSystem[T]`)
  - *State that must round-trip:* `time`; per wheel `inContact`, `compression` (the next step's `compVel = (comp − ws.compression)/h` only runs when `wasContact`, world.nim:5007–5009, so both are true carried state), `omega`, `spinAngle`, `steerAngle`, `transient.u/v` (relaxation-length tire state), `sinkage`; per vehicle `controls` (user input that persists across steps).
  - *Written for hash and query parity:* `groundBody`, `groundDenseIdx` (rebuilt and checked against the restored arena), `contactPoint/Normal`, `compressionVel`, `suspForce`, `normalLoad`, `fx/fy/mz`.
  - *Config:* `WheelConfig` (incl. `PacejkaParams`), `AxleConfig`, `wheelbase`, `chassis`, `soils` (`SoilParams`).
  - *Reference:* Jolt `VehicleConstraint::SaveState` writes per wheel `mAngularVelocity`, `mAngle`, contact body/sub-shape/position/normal/lateral and `mSuspensionLength`, plus the controller inputs (`mForwardInput/mRightInput/mBrakeInput/mHandBrakeInput`) and `mPreviousDeltaTime` (WheeledVehicleController::SaveState). This matches our split: controls and the previous suspension length are state. Source: https://github.com/jrouwe/JoltPhysics/blob/master/Jolt/Physics/Vehicle/VehicleConstraint.cpp and .../WheeledVehicleController.cpp (fetched 2026-12-28).
- **FRAC** (`BrittleFractureSystem[T]`)
  - *State:* `enabled`, `nextSeed` (PRNG stream; it must round-trip or fragments differ after restore), `totalEvents`, per entry `handle/generation/cooldownRemaining/active`.
  - *Config per entry:* the full `BrittleBodyDesc`, including `poly: CfConvexPolyhedron`. Child fragments carry their own clipped polyhedra, so the payload is variable size.
  - *Events:* `lastEvents` is read through the public `fractureEvents` accessor. Serialize it (with `childHandles`) for query parity, as MARN/MOOR do with derived hashed outputs. Size it with limits.
  - *Derived:* `scratch.*`.
  - The fragment rigid bodies already round-trip through the arena chunks. FRAC adds only the brittle bookkeeping, so every entry handle must be validated against the restored arena (`staticRefsSatisfied`).

## 4. New `SnapshotLimits` fields (fail-loud caps, Note 226 style)
`maxOrbitalCentrals`, `maxSpacecraft`, `maxNBodyBodies`, `maxVehicles`, `maxWheelsPerVehicle`, `maxAxlesPerVehicle`, `maxSoils`, `maxBrittleBodies`, `maxPolyVertices`, `maxPolyFaces`, `maxFaceVerts`, `maxFractureEvents`, `maxChildHandlesPerEvent`. Over-cap input gives `seLimitExceeded` before any allocation (pre-allocation count caps from `universal-binary-codec-nim`).

## 5. Traps to check in Slots 1–2
- **T1 (parseHeader mask check):** snapshot.nim:1015 still has the comment "only bits 0..2 are allowed". Confirm the live check uses `subsystemMaskOf(high(SnapshotSubsystem))` or similar, so bits 5–7 pass once the enum grows and stay rejected in older decoders.
- **T2 (polyhedron face indices):** decoded `CfPolyFace.verts` indices must be range-checked against `vertices.len` (`seBadChunkLayout`). A malformed snapshot must never index out of bounds.
- **T3 (fracture + v1 partial):** keep Note 226's rule. v2 replaces or resets each covered subsystem by its bit; v1 `sfPartial` leaves it untouched.
- **T4 (vehicle groundDenseIdx):** a dense index is not stable across arena compaction. Write it, but recompute or validate it on restore from `groundBody`.
- **T5 (aero wind = nil but attachments present):** aero stays uncovered in wave 2. Check that `coveredSubsystems` and the partial path still give `seUnsupportedActiveSubsystem` when aero is mixed with covered systems.

## 6. Draft gate plan (to be frozen in Slot 2)
- **S61-1** save → restore → N steps bit-exact `worldStateHash` parity vs an uninterrupted run, for each of ORBT/VEHI/FRAC, in f64 and f32, end-to-end through `step()`.
- **S61-2** adversarial sweeps:
  - vehicle: save mid-air, at touchdown (the `wasContact` edge), during hard braking (large transient slip), and on soft soil (sinkage);
  - orbital: save mid-burn with propellant at 100%, 50% and ~0%, J2–J4 on, Barnes–Hut and direct;
  - fracture: save during cooldown, after a gen-2 cascade, and just before the threshold.
- **S61-3** combined scene (vehicle + fracture + PROP/MARN) gives the right mask and byte stability (save twice gives identical bytes).
- **S61-4** fuzz and truncation: every byte-truncation prefix of each new chunk is rejected; out-of-range face index and over-cap counts are rejected; no crash.
- **S61-5** `hashOrbitalSystem` now covers nbody handles and central config; the negative control (swapped membership) gives a different hash.
- **S61-6** articulation/MPM/EM/aero scenes still fail loud.
- **S61-7** rigid-only worlds keep the byte-identical v1 output; wave-1 and Slice 58/60 snapshot tests stay green.
- **S61-8** an `examples/` rollback demo (vehicle) and a benchmark row for the snapshot cost per subsystem (≤ 10% of step).

## 7. Cartograph (cg-dept / cg-widget)
- `.cartograph/` is linked (departments: modeling, modeling-sendcutsend-dfm-python, universal, woodworking). No physics department exists.
- Searched `.cartograph/library/universal` for `codec|snap|serial|binary|arena`. The hits are `universal-binary-codec-nim` v1.0.0 (CRC-32C, BinWriter/BinReader, chunk envelopes, count caps; already live-imported as `cgCodec`) and `universal-gen-arena-nim` (`cgArena.GenSlotTableSnapshot`). **Reuse both. No new codec code.**
- `universal-vehicle-tire3d-nim` (`TireTransientState`, `PacejkaParams`, `SoilParams`) and `universal-convex-fracture3d-nim` (`CfConvexPolyhedron`) supply the payload types. Their encoders belong in `snapshot.nim`, not in those widgets, so they stay serialization-free.
- **Extraction candidate (judged in Slot 2):** a generic "length-prefixed seq of POD / seq of seq[int32]" bulk helper as `universal-binary-codec-nim` v1.1.0. Note 228's 10%-of-step gate failed for wave 1 (≤ 1.24%), so extract only if the polyhedron and event encoders really repeat the same pattern three or more times.

## 8. Next (Cycle 241, Slot 1)
Write a poison probe for all three subsystems in f64 and f32: corrupt each candidate field after restore, step, and check whether the hash diverges. This confirms the state/derived split in §3. Also measure payload sizes for a 4-wheel car, a 3-central + 2-spacecraft orbit and a 3-generation fracture cascade, read the T1 mask check, and prototype the FRAC polyhedron encoder plus its index-validation fuzz.
