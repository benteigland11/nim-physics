# 242 — Slice 61 Probe: ORBT/VEHI/FRAC Field Classification (poison probe)

**Cycle 241 · Slot 1 · Odd Hardening Track (Build Slice 61, Cycles 240–243)**

## 1. Method
Probe file: `vault/prototypes/slice61_snapshot_field_probe.nim`. It uses the same read-before-write poisoning as Note 226.
- Build a scene, warm it up, and copy the world.
- Poison one field in the copy, then step both worlds 120 × (1/60 s) through the real `step()`.
- Compare `worldStateHash`. If the hashes diverge, the field is **STATE** (it must be serialized). If they match, the field is **DERIVED** (rebuilt each step).
- Each subsystem has a positive control (a field that must diverge).

Scenes:
- **VEHI:** the 4-wheel car from `test_slice50` `buildDetWorld` (throttle 0.6, steer 0.08, substeps 2), poisoned after 60 steps of warm-up.
- **ORBT:** a central body with J2 and atmosphere, 3 n-body members in Barnes–Hut mode with quadrupole, and one spacecraft with gravity gradient, drag and a burning thruster. Poisoned after 60 steps of warm-up.
- **FRAC:** the projectile-vs-block scene from `test_slice46` S46-5, with `maxGeneration` 2 and `cooldownSteps` 30. Poisoned either before the impact (warm 0) or after it (warm 20).

Command: `nim c -r -d:release --path:src`, Nim 2.4.4, run in both f64 and f32.

## 2. Results (f64 and f32 gave identical verdicts; **0 surprises** against the Note 241 predictions)
| Subsystem | STATE (hash diverged) | DERIVED (hash identical after 120 steps) |
|---|---|---|
| VEHI | wheel `omega` (control), `compression`, `inContact`, `transient.u/v`, `spinAngle`, `controls.throttle`, `time` | `compressionVel`, `suspForce/normalLoad/fx/fy/mz`, `contactPoint/Normal`, `groundBody` + `groundDenseIdx`, `steerAngle` (rewritten from controls each step), `sinkage` (scene has no soil) |
| ORBT | `propellantMass` (control), `time`, `thruster.active`, fixed central `pos` | `scratchPos/Acc/Mass`, `scratchDenseIdx`, `bhTree`, `nbodyBodies` order (reversing it did not change the hash) |
| FRAC | `nextSeed`, `totalEvents`, `bodies[i].active` (pre-impact); `cooldownRemaining`, `generation` (post-impact) | `scratch`, `lastEvents` |

**Hash gap confirmed (gate S61-5).** Two changes leave the hash unchanged at the moment they are made:
- replacing an n-body member (`nbodyBodies[2] = nbodyBodies[1]`, same length);
- doubling `centrals[0].atmoRho0`.

This is true in both precisions. `hashOrbitalSystem` must add the member handles, central `body`, and `atmoRefRadius/atmoRho0/atmoScaleHeight`. Adding them changes the hash value, so any test that stores a golden orbital hash must be re-baselined, and the build has to say so in its notes.

## 3. Payload sizes (from the probe)
- **FRAC cascade:** the first fracture happens on step 0 (a speculative contact inside the first step). It produces 13 brittle entries: the parent and 12 fragments. Polyhedra hold 180 vertices, 116 faces and 540 face indices in total; the largest single polyhedron has 20 vertices and 12 faces. Estimated polyhedron payload: **6,944 B (f64) / 4,784 B (f32)**, before the ~50 B of per-entry desc scalars. FRAC is by far the largest wave-2 chunk.
- **VEHI** and **ORBT** are fixed-size per item. By scalar count they are about 21 scalars + 3 flags/handles per wheel, about 40 scalars per wheel config, and about 16 scalars per central/spacecraft. That is under 2 KB for the 4-wheel car and under 1 KB for the orbit scene. The build wake should measure the real encoded bytes and add them to the benchmark row.
- **Proposed default limits:**
  - `maxBrittleBodies` 4096, `maxPolyVertices` 256 per polyhedron, `maxPolyFaces` 256, `maxFaceVerts` 64;
  - `maxFractureEvents` 1024, `maxChildHandlesPerEvent` 256;
  - `maxVehicles` 256, `maxWheelsPerVehicle` 16, `maxAxlesPerVehicle` 8, `maxSoils` 4096;
  - `maxOrbitalCentrals` 64, `maxSpacecraft` 4096, `maxNBodyBodies` 65536.

  These are generous against the observed maxima of 20 vertices and 12 faces, and each one is still checked before allocation.

## 4. Traps updated
- **T1 resolved by reading the code:** `SubsystemMaskBits = 0b11111'u32` (snapshot.nim:164) gates both `snapshotSubsystems` (l.432) and `parseHeader` (l.1016). The build must widen it to `0xFF'u32`, ideally computed from `high(SnapshotSubsystem)` so it cannot go stale again, and fix the stale "bits 0..2" comment at l.1015. An S61-4 fuzz test must show that bit 8 is still rejected with `seBadFlags`.
- **T4 confirmed:** `groundBody` and `groundDenseIdx` are derived. Write them only for query parity, re-derive `groundDenseIdx` from `groundBody` against the restored arena, and never trust the dense index on the wire.
- **New T6, derived but hashed:** `suspForce`, `fx`, `fy`, `mz` and the other wheel outputs are hashed but rebuilt every step. They must be serialized, otherwise the immediate post-restore `worldStateHash` differs even though the trajectory is identical. This is the same rule as wave 1.
- **New T7, events are derived but public:** `lastEvents` does not affect the trajectory and is not hashed, but users read it through `fractureEvents()` right after a step. Serialize it so that a restore lands on the same frame-visible event list. Gate S61-1 should compare `fractureEvents` element by element after restore.

## 5. Cartograph
No change from Note 241. `universal-binary-codec-nim` handles the chunk envelopes, the CRC and the count caps; `universal-gen-arena-nim` handles validation of handle generations. The FRAC polyhedron is the only nested variable-length payload (seq of seq[int32]). On its own it does not meet the "three or more repetitions" bar for a codec v1.1.0 bulk helper, so the extraction is deferred unless the Slot 2 draft encoder shows the repetition.

## 6. Next (Cycle 242, Slot 2 — spec freeze)
- Freeze the exact ORBT/VEHI/FRAC wire layouts and the limits.
- Freeze the `applySubsystems` replace/reset semantics.
- Freeze the hash-gap fix and its golden-hash fallout: grep `tests/` for stored orbital hashes.
- Freeze gates S61-1..8 with the adversarial sweep matrix.
- Freeze the example and benchmark row.
