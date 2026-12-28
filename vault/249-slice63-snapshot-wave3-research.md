# 249 — Slice 63 Research: Snapshot Coverage Wave 3 (articulations, EM, aero wind registry)

**Cycle 248 · Slot 0 · Odd Hardening Track (Build Slice 63, Cycles 248–251)**

## 1. Why this question
Slice 63 is a hardening slice. Backlog items 0–5 are done. Item 6 (snapshot coverage) is still open, and four optional subsystems still make `saveCheckpoint`/`saveWorldBytes` return `seUnsupportedActiveSubsystem`: `articulations`, `mpmSystems`, `emSystem` and `aeroSystem`. The list comes from `activeOptionalSubsystems` in `src/nim_physics/dynamics/snapshot.nim:428`. So rollback, replay and save games still fail for any robot, ragdoll, rotorcraft, magnet or MPM scene.

Test-suite sharding (backlog 0, follow-up b) was the other candidate. I rejected it for this slice. In `build/test_runs/timings.tsv` the 62 files sum to 4763 s, so Σ/8 = 595 s, and the longest file (slice15) is 492.6 s. The Slice 62 wall time was 606.0 s, which is already Σ/8-bound. Sharding the longest file would save little until the box has more workers.

## 2. Wave 3 scope proposal
I read each candidate's source this cycle:

| Subsystem | Source | LOC | Closures / pointers? | Variable-size data |
|---|---|---|---|---|
| `articulations` | `dynamics/articulation.nim` | 1290 | none | links × `ArtLinkDef` (incl. `ConvexShape` collider), packed q/dq/tau |
| `emSystem` | `fields/electromagnetics.nim` | 221 | none | dipoles, conductors, sheets, loops, segments, particles |
| `aeroSystem` | `fields/aerodynamics.nim` | 246 | **`wind: AeroWindFn` ({.nimcall.} proc) + `windCtx: pointer`** | attachments (incl. `AirfoilPolar`, `RotorSpec`, Wagner `wagY1/wagY2` seqs) |
| `mpmSystems` | `soft/mls_mpm.nim` + widget `universal-mls-mpm3d-nim` | 253 + widget | none | particles (pos, vel, C, F, mass, vol0, Jp, matIdx) + tau; dense grid nx·ny·nz |

**Proposal:** wave 3 = **ARTI (mask bit 8, rank 17), EMAG (bit 9, rank 18), AERO (bit 10, rank 19)**. Wave 2 used ranks 14–16, so `NumChunkRanks` becomes 20 and `SubsystemMaskBits` becomes 0x7FF. **MPM is wave 4** (bit 11, rank 20) because of its payload size and the grid-stamp trap (T3). With MPM as the last uncovered subsystem, wave 4 can close backlog item 6.

## 3. State vs config vs derived (first pass; Slot 1 poison probe confirms)
Same method as Notes 226 and 242: serialize config + state in full, rebuild derived scratch, and serialize hashed outputs so a restored world hashes identically right away.

### ARTI (`Articulation[T]`, plus world `artGenCounter`)
- *State:* `basePos`, `baseRot`, `baseVel`, packed `q`, `dq`, and `tau` (user-applied and persistent across steps, like vehicle `controls`), plus `alive` and `handle{index,gen}`. The world's `artGenCounter` must round-trip, or a handle created after restore can collide with a stale handle.
- *Config:* `floatingBase` and each `ArtLinkDef`: parent, jointKind, axis, xTree, mass, com, inertiaCom, armature, damping, stiffness, targetPos, the full limit config, collider (hasCollider, `ConvexShape`, colliderOffset, friction, restitution, selfCollide). `qOffset/vOffset/nQ/nV` are derived from links, so the build rebuilds them through `finalizeArticulation` and checks them against the stream.
- *Derived (rebuild, not serialized):* `xParent, xWorld, qWorld, v, c, pA, a, fExt, fImp, dV, IA, U1, D1, u1, U3, D3inv, u3, cholBase, impVisited, impPath, linkInertia, qTree, impMu1, impMu3, ddqBuf, rneaF`. After decode, call `forwardKinematics` so that `xWorld`, which the broadphase and contact generation read, matches the saved pose before the first step. Probe question P1: is `fExt` cleared each step (`articulation.nim:251` zeroes it per link), or can a user apply it between steps and expect it to persist?
- **Finding (dead stamp):** `curStamp` is never written anywhere in `src/`, and `impStamp` is only resized (`articulation.nim:203`), so `onChain = (impStamp[i] == curStamp)` (line 999) is always `0 == 0` = true. Both are effectively constants, so they need no serialization. Logged as OQ-S63-1: is this a missed optimization (walk only the impulse chain) or a latent bug? Slot 1 should check that `applyImpulseInternal` gives the same result either way.
- *Not state:* `w.scratch.artContacts` and `artLimits` are rebuilt every step (`world.nim:3292` and `3497` `setLen(0)`; the accumulated `jn/jt1/jt2/jAccum` do not warm-start across steps). No ART contact cache exists to serialize. This differs from the rigid contact cache.
- *Validation:* each collider `ConvexShape` goes through the existing shape decoder and limits. `parent < idx` topological order is checked on decode (reject with `seBadPayload`). Quaternion slots in `q` for spherical joints are restored bit-exact and not renormalized.

### EMAG (`EmSystem[T]`)
- *State:* `particles[].pos/vel/active` (charged particles are integrated by Boris / Higuera–Cary).
- *Config:* `cfg` (EmConfig incl. `speedOfLight`), `uniformB`, `uniformE`, and dipoles, conductors, sheets, loops and segments with their `body: BodyHandle` and parameters. `particles[].qOverM/pusher` are also config.
- *Derived:* all of `scratch` (`EmSubstepScratch`, rebuilt each substep).
- *Validation:* every non-invalid `body` handle must resolve in the restored arena (`staticRefsSatisfied`), as VEHI/FRAC do.

### AERO (`AeroSystem[T]`) and the wind callback registry
- *State:* `time` (wind fields are time-indexed), Wagner lag states `wagY1/wagY2` per lifting surface (unsteady lift memory; they must round-trip or post-restore lift differs).
- *Hashed outputs (serialize for hash parity):* `lastVi`, `lastThrust`, `lastTorque`. `world.nim:4690` writes them as outputs, and `solveRotor` does not read `lastVi` as a warm start (probe P2 confirms), but `hashAeroSystem` hashes them (`aerodynamics.nim:242`).
- *Config:* `rhoMode, rho, groundY`, and per-attachment kind, body, active, surface geometry + `AirfoilPolar`, tail params, wagner and groundEffect flags, `RotorSpec`, omega, hubOffset, shaftAxis, radius, magnus.
- *Derived:* `scratchDenseIdx/Force/Torque/Rot`.
- **The wind problem:** `wind` is a raw `{.nimcall.}` function pointer and `windCtx` is a user `pointer`. Neither can be serialized portably: the address changes across processes and builds. Reference engines do not serialize callbacks:
  - **Jolt** `StateRecorder`: "only the state that is modified by the simulation is saved, configuration settings like body friction or restitution, motion quality etc. are not saved and need to be saved by the user if desired." (https://jrouwe.github.io/JoltPhysics/class_state_recorder.html, fetched 2026-12-28.)
  - **MuJoCo:** control callbacks are global function pointers (`mjcb_control = mycontroller;`) installed by the program, not part of `mjData`. The full physics state (`mjSTATE_FULLPHYSICS`) is `qpos, qvel, act, history, plastic` plus `time` and `plugin_state`. `userdata` is user memory "untouched by the engine" and "can be used by callbacks". (https://mujoco.readthedocs.io/en/latest/programming/simulation.html, fetched 2026-12-28.)
  - **Rapier:** serde serializes the physics structures. Hooks and event handlers are passed to `step` each call and are not stored in the world. (https://rapier.rs/docs/user_guides/rust/serialization, fetched 2026-12-28.)
- **Proposed design (Option R, a named registry):**
  - `registerWind*(w: var PhysicsWorld[T]; name: string; fn: AeroWindFn[T])` stores `(id = fnv1a32(name), fn)` in a small world-level registry seq. Re-registering the same name replaces fn. An id collision between different names raises.
  - `setWindByName*(w; name; ctx: pointer = nil)` sets `aeroSystem.wind/windCtx` and `aeroSystem.windId`. The existing `setWind(fn, ctx)` stays for compatibility and sets `windId = 0` ("anonymous").
  - The AERO chunk writes `windId: u32` and a `windHasCtx: u8` flag, never the pointers.
  - On decode: `windId == 0` and no wind → wind nil. `windId != 0` → look it up in the **target** world's registry. If found, bind fn and **keep the target world's current `windCtx`** (ctx is user memory, as in MuJoCo `userdata`). If not found → new `seWindNotRegistered` and no mutation of the world (restore is all-or-nothing, as today).
  - **Save with an anonymous wind** (`wind != nil`, `windId == 0`): strict save returns `seUnsupportedActiveSubsystem` as today (loud). `allowPartial` saves AERO with `windId = 0` and sets `sfPartial`, so the restore comes back with no wind.
  - The registry itself is not serialized (it is process configuration, like Jolt's settings), and `hashAeroSystem` hashes `windId`, not the pointer.
  - This keeps `AeroWindFn` `{.nimcall, gcsafe.}`, with no closures and no ORC environment, so the parallel substep stays allocation-free.

### MPM (deferred to wave 4; traps recorded now)
- *State:* particles (all fields), `particleTau` + `tauDirty`, materials, cfg, `invH`.
- **T3 grid-stamp trap:** grid nodes are lazily reset by stamp (`if nodeStamp[idx] != stepStamp`, widget line 682). On a rollback *into the same world*, `nodeStamp` holds stamps from steps after the snapshot. Restoring `stepStamp` to an older value would make the next `inc stepStamp` match stale nodes and read old grid mass and momentum. The fix: on restore, zero `nodeStamp` and `activeNodes` (the grid is derived) and keep or reset `stepStamp`. The numerics do not depend on the stamp value.
- **T4 tau trap:** `particleTau` is recomputed only when `tauDirty` (widget line 629). Otherwise the post-G2P value from line 804 is reused. Either serialize tau, or prove that `projectAndComputeTau(p)` at step start is bitwise equal to the line-804 value (both call the same function on the same particle).

## 4. Traps for the build (wave 3)
- **T1:** `artGenCounter` lives in `PhysicsWorld`, not in `Articulation`, so the ARTI chunk header must carry it.
- **T2:** `hasActiveOptionalSubsystem` / `activeOptionalSubsystems` drop articulations and EM. Aero leaves when the wind is nil or registered. The slice53 S53-8 guard blocks and the slice57/61 mask fuzz must be **amended, not weakened** (Slice 61 precedent).
- **T3/T4:** MPM (wave 4).
- **T5:** `forwardKinematics` after ARTI decode. Without it, the first post-restore broadphase uses stale `xWorld` and the contacts differ (hash mismatch on step 1).
- **T6:** AERO restore with `windId` not registered must leave the world untouched (atomicity). Reuse the decode-into-scratch-then-commit path.
- **T7:** check articulation-to-rigid references. An `ackWorldBody` contact uses a dense body index, but it is rebuilt per step, so no cross-reference is persisted. Confirm that no persistent art↔body joint exists (probe P3).

## 5. Draft gates S63-1..8 (finalized in Slot 2)
- **S63-1 Bit-exact rollback, ARTI:** a floating-base 12-link ragdoll (revolute + spherical with limits) plus a fixed-base 6-DOF arm with PD targets, dropped onto rigid boxes. Save at step 120, run to 240, restore, rerun: world hash equal at every step 121..240, f64 and f32.
- **S63-2 EMAG:** a dipole pair on rigid bodies, a coil loop and 64 Boris/Higuera–Cary particles in uniform B+E. Same rollback parity.
- **S63-3 AERO:** a Wagner lifting surface + a rotor + a Magnus sphere with a registered time-dependent gust wind. Same parity. Cross-world restore into a fresh world with the same registration gives the same hash.
- **S63-4 Wind registry errors:** unregistered id → `seWindNotRegistered` with an unchanged world hash. Anonymous wind with strict save → `seUnsupportedActiveSubsystem`. With allowPartial → `sfPartial` and wind nil after restore. A name collision raises.
- **S63-5 Adversarial sweep:** articulation link counts {1, 4, 16, 64}, mass ratios {1, 100, 1e4}, dt {1/60, 1/240}, EM particle counts {0, 1, 1024}, aero attachment counts {1, 8, 32} × {f32, f64}. Zero parity mismatches, and a decode-fuzz pass (truncation and bit flips) never crashes.
- **S63-6 Mask and legacy:** v1 rigid-only streams remain byte-identical. v2 streams from Slices 57/61/62 still load. Unknown mask bit 11+ is rejected. Mask bit ↔ chunk-presence consistency.
- **S63-7 End-to-end `step()`:** a mixed scene (ragdoll + magnets + rotor + rods) through `PhysicsWorld.step` with rollback every 30 steps for 600 steps: hash trace equal to the uninterrupted run.
- **S63-8 Cost and allocs:** alloc audit 0/0 on save/restore with a warm checkpoint. Record save/restore % of step (the Slice 61 open item, target ≤ 10%, report honestly). Add a `snapshot_wave3_save_restore` bench row and an `examples/snapshot_rollback_ragdoll.nim`.

## 6. Cartograph
- Searched `.cartograph/library/universal` (51 widgets) for snapshot, serialization, codec, registry, callback, hash and checkpoint. Reused: **`universal-binary-codec-nim`** (already imported by `snapshot.nim:28`: little-endian codec, CRC32C, chunked container) and **`universal-fp-state-hash-nim`** (via `determinism.nim`; FNV-1a can also derive the wind ids). Related engine widgets already live-imported: `universal-featherstone-aba-nim` (articulation ABA), `universal-electromagnetics3d-nim`, `universal-aerodynamics3d-nim` and `universal-mls-mpm3d-nim`.
- No registry or named-callback widget exists. **Extraction candidate:** `universal-named-fn-registry-nim`, a generic `NamedFnRegistry[F]` (fnv1a32 id, collision check, register/lookup/remove, no allocation on lookup). Extract it only if Slot 2 confirms a second user (for example a future MPM boundary callback or user force fields). Otherwise keep it in `aerodynamics.nim`; one user does not justify a widget.
- No widget edits in `.cartograph/library/`. Department check: only `woodworking` exists, so it is not relevant.

## 7. Slot 1 plan (Cycle 249 — poison probe)
1. A poison probe in `vault/prototypes/s63_probe.nim`: for each field class above, perturb derived fields after a step (NaN-poison scratch), restore only state + config, step, and compare hashes. Confirm that the derived list is complete for ARTI, EMAG and AERO, in f64 and f32.
2. P1 fExt persistence, P2 `lastVi` not a warm start, P3 no persistent art↔body joint, OQ-S63-1 dead stamp (with `onChain` forced true vs a real chain: same result?).
3. Measure ARTI/EMAG/AERO payload sizes for the S63-1..3 scenes and propose `SnapshotLimits` caps (maxArticulations, maxArtLinks, maxEmItems per kind, maxEmParticles, maxAeroAttachments, maxWagnerStrips, maxPolarPoints).
4. Prototype the wind registry API in isolation (register, lookup, collision).
