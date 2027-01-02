# 370 — DF-1b research: deterministic flight-take export and sim-clock events

**Cycle 360 (Slot 0), Jan 1, 2027.** Research for Build Slice 91 (Cycle 363). Base commit `96ebcc3c4a53a2821e08ced96856feabc55f4031`. No engine code changed; no full test suite run.

Labels: **[V]** checked this cycle against repository source or a fetched external source; **[C]** computed by scratch scripts in `/workspace/df1b-cycle360/`; **[P]** proposed design choice or tolerance; **[U]** unverified.

## 1. Question and summary

**Question:** What minimal, stable `flight_take.json` schema and engine hooks let nim_animation render a deterministic flight take from `PhysicsWorld`, with every discrete event on the 48 kHz clock, without changing the simulation or losing events between saved samples?

Confirmed against the roadmap: note 365 addendum and note 368 §1 put the export first in DF-1b, followed by FLGT snapshots. Note 365 also says the first blocked film scene is the Cobra and F-22 reversal, so DF-2 should follow soon. Slice 91 is an odd slice, which fits hardening and usability.

Recommendations:
1. Implement an opt-in recorder inside the world, so all public stepping paths record through the same hooks. Export JSON with named channels and flat rows.
2. Detect events at every flight substep and publish them only after the outer step passes its final diagnostics. Time comes from integer step counts.
3. Default to saving every outer step (60 Hz in the proposed scene). Use linear position and shortest-arc quaternion interpolation; offer cubic Hermite as a declared alternative.
4. Scope Slice 91 to the export, event stream, and FLGT snapshots/rollback, in that order. Move the other deferred DF-1b items behind DF-2 (§8).

## 2. Current engine facts [V]

- `aircraftState` (`dynamics/world_flight.nim` 293–318) returns committed position, world velocity, and the aerodynamic orientation `c.rot * conj(a.principalRot)`. The rigid body's own rotation is the principal-axis rotation. Export the aerodynamic orientation.
- World axes are +X north, +Y up, +Z east; Y = 0 is sea level. The exported aerodynamic frame is +X forward, +Y up, +Z right. Body rates and load factors are aerospace: x forward, y right, z down (note 368 §4).
- Telemetry mixes time phases: air data are recomputed from the committed pose, while load factors and thrust come from the last flight evaluation. Engine power and actuator surfaces advance after that evaluation. Contact flags are added after the pose commits. The header must describe this.
- Schedule entries apply at the **beginning** of the first substep whose start time reaches them, within `flightTimeTolerance`. Several distinct schedule entries for one aircraft can apply at the beginning of the same substep.
- `a.flags` is overwritten at each flight evaluation. `stickyFlags` only records that a flag occurred at some point, and `clearAircraftStickyFlags` resets it. Neither frame-end flags nor sticky flags can reconstruct repeated pulses that start and end within a frame.
- Flight substep hooks run only while `w.flight.liveCount > 0` (`world.nim` 7368, 7543). A recorder needs its own outer-step clock so removing all aircraft does not stop time.
- Both serial and parallel paths reach `finishStepPostSolve`; contacts are collected at its end (3488). Flight contact collection uses the world's existing contact buffers.
- `guardedWorldStep` (`world.nim` 8259–8313) performs additional post-step checks. Committing a sample inside `finishStepPostSolve` could therefore publish a step that subsequently fails.
- Default faults latch and do not restore. Only `tryStepRollback` and `tryStepParallelRollback` restore. `saveCheckpoint` and `restoreCheckpoint` encode and decode the whole world, so embedding all accumulated take data in FLGT would make rollback cost grow with every step.
- Snapshots still end at `ssFlex`, bit 22; `NumChunkRanks` = 32. FLGT remains bit 23, rank 32.
- The binary codec converts −0.0 to +0.0 on both writing and reading. Flight air angles use `arctan2`, which distinguishes the signs of zero.
- DF-1 writes only diagnostic CSV/JSON in `tests/df1_scene.nim`. It already stores 64-bit hashes as decimal strings.

### Probe results [C]

Nim 2.4.4, `floatprobe.nim`:
- `%NaN` in `std/json` serialized to the JSON **string** `"nan"`. The recorder must reject non-finite values before converting them to JSON.
- Float32 0.1 serialized through `std/json` as `0.10000000149011612`, the widened value. Float64 0.1 serialized as `0.1`. Writing native float32 strings can shorten files; either is valid if the original precision round-trips.
- Summing substeps for 180 s at 60 Hz × 4 substeps drifted from 180 s by +9.388 × 10⁻⁶ s with float32 steps and −8.154 × 10⁻¹¹ s with float64 steps. This is why exported ticks must be computed by integer multiplication. Do not change the existing flight clock or controller timing.
- `arctan2(−0, −1)` = −π and `arctan2(+0, −1)` = +π.

Interpolation on saved DF-1 traces, `interp.py`: those traces are only 10 Hz, so this measures coarse decimation, not the proposed 30 or 60 Hz rates.

| Saved interval | Aircraft A, f64: max linear position error | Aircraft B, f64 |
|---|---:|---:|
| 0.5 s | 1.307 m | 1.326 m |
| 1 s | 5.386 m | 5.491 m |
| 2 s | 20.809 m | 20.855 m |

The DF-1 diagnostic output rate is therefore unsuitable as the film default. For a constant-acceleration segment, the midpoint error of linear interpolation is approximately `a·Δt²/8`. At 9 g this gives about 3.06 mm at 60 Hz, 12.3 mm at 30 Hz, and 110 mm at 10 Hz [C]. These are estimates; measure against every outer step in the build.

Float32 spacing is 1.95 mm at 30,000 m and 3.91 mm at 35,000 m [C]. Keep the declared origin fixed throughout a take.

## 3. Reference systems and formats

| Reference | Observed behavior | Consequence for DF-1b |
|---|---|---|
| JSBSim | Separate CSV, tabular, socket, FlightGear, and terminal outputs. Output is suppressed while trimming. `SetRateHz` converts a requested rate to a rounded integer simulation-step divisor and caps the request at 1000 Hz. Text output uses a fixed 10–14 digits depending on channel. [S3] | Use an explicit integer `every`, with frequency declared in the header. Reject incompatible rates instead of silently changing them. Require round-trip numeric output. |
| FlightGear | `.fgtape` distinguishes normal memory recordings, high-resolution continuous recordings, and single-frame recovery recordings. A normal file has a header, metadata, and a description of the signals in each frame. [S4] | Separate the film take from the FLGT continuation snapshot. Describe channels once in the header. |
| glTF 2.0 | Right-handed, +Y up, metres, radians. Node rotations are XYZW. STEP holds discrete values; linear rotation uses shortest-arc SLERP. An asset's front faces +Z, with left +X. [S1] | Same world handedness and quaternion order, but mesh-local axes differ. Store the body-axis convention explicitly. Convert mesh axes in the consumer. |
| Cesium | Sampled properties support Hermite interpolation; forward and backward extrapolation default to NONE. [S9] | Declare interpolation per channel. Reject playback queries outside the recorded range by default. |
| MuJoCo | `mjSTATE_INTEGRATION` contains the inputs needed to continue forward dynamics identically. [S7] | A playback take is not a restart state. FLGT must preserve controller, schedule, dataset, and telemetry state. |
| Jolt | `StateRecorder` restores earlier simulation state and can validate determinism by rewinding and repeating a step. Configuration may need separate saving. Contact listeners can run on multiple threads with nondeterministic callback order. [S5, S6] | Store aircraft datasets in full or verify their digests. Sort contact events explicitly. Test rewind by comparing the repeated step. |
| MCAP | Separates schemas and channels from timestamped messages; messages have sequence counters, log time, and publish time. [S10] | Useful optional sidecar later. Keep one JSON file now to match the existing nim_animation handoff. |
| OpenTimelineIO | Editorial interchange format with its own time library, `opentime`. Not a media container. [S11] | The shot layer can map integer take ticks to editorial time later; no dependency is needed in nim-physics. |

Shoemake introduced quaternion curves for animating rotations [S12]. Shortest-arc interpolation cannot reveal motion larger than a half-turn between two samples; sampling at 60 Hz reduces ambiguity, and the recorder can also monitor the accumulated rotation across substeps. Proposed check: measure the accumulated angle between successive outer-step orientations and report an error if a saved interval accumulates π or more [P].

Fiedler describes keeping a fixed physics timestep and interpolating between physics states for rendering [S13]. The renderer reads the locked take; interpolation never feeds back into the world.

RFC 8259 forbids NaN and infinity in JSON and recommends unique object names. Integer values within ±(2⁵³−1) are interoperable [S2]. RFC 8785 specifies canonical JSON and likewise requires failure on non-finite numbers [S14]. DF-1b needs deterministic bytes, but does not need to claim RFC 8785 compliance unless it implements that exact canonicalization. Ryu is a published approach to shortest round-trip decimal conversion [S15].

JSBSim models fuel in positioned tanks, and its mass-balance model accounts for fuel burn [S16]. That supports deferring fuel burn: it changes mass, centre of gravity, and inertia, and currently conflicts with DF-1's constant-mass checks. No JSBSim or other third-party source is copied into the repository.

## 4. Proposed schema: `nim_physics.flight_take` 1.0 [P]

### 4.1 Document

```json
{
  "format": "nim_physics.flight_take",
  "version": {"major": 1, "minor": 0},
  "status": "complete",
  "engine": {"revision": "<40 lowercase hex commit>", "dirty": false, "precision": "f64"},
  "input": {"fingerprint_algorithm": "fnv1a64-flight-input-v1", "fingerprint": "0123456789abcdef", "plan_sha256": null, "plan": null},
  "clock": {"ticks_per_second": 48000, "hz": 60, "substeps": 4, "every": 1, "start_tick": 0, "end_tick": 4320000},
  "coordinates": {
    "handedness": "right", "world_axes": {"x": "north", "y": "up", "z": "east"},
    "body_axes": {"x": "forward", "y": "up", "z": "right"},
    "quaternion": "xyzw", "orientation": "body_to_world", "position": "center_of_gravity",
    "rates_and_loads": "aerospace_forward_right_down",
    "length": "m", "angle": "rad", "time": "s", "mass": "kg", "force": "N",
    "origin": {"description": "world origin; Y=0 is sea level", "georeference": null},
    "sea_level_y_m": 0
  },
  "environment": {},
  "terrain": null,
  "sampling": {"pose": "committed_outer_step_end", "loads": "last_flight_evaluation"},
  "channels": [],
  "samples": [],
  "aircraft": [],
  "entities": [],
  "events": [],
  "unavailable_channels": ["calibrated_airspeed", "pilot", "fuel", "structure", "damage", "thrust_vectoring"],
  "final_state_hash": "<decimal uint64>"
}
```

This example is abbreviated. The environment object contains atmosphere mode, boundary policy, wind, and gravity. `terrain` stays null until DF-5; then it carries the DEM path or identifier, hash, projection, local origin, water level, and resolution requested by the Dogfight Blocking bot.

- **Samples:** shared global list, each entry `[step, tick]`, beginning with the initial state. Include the final committed state even when the final step is not a multiple of `every`.
- **Aircraft:** unique caller-assigned stable string `id`, slot and generation, dataset name, revision, digest, and a reference to the data provenance/attribution. Store the first and exclusive last indices into `samples`, plus flat numeric `rows`. Each row has exactly one value per declared channel. An aircraft removed and replaced in the same slot gets a different id. Later-added aircraft begin at the next saved sample; removal ends visibility at the removal time. Do not interpolate through a removal.
- **Channels:** `{name, unit, interpolation}`. Proposed 33 scalar channels:
  `x_m, y_m, z_m, qx, qy, qz, qw, vx_mps, vy_mps, vz_mps, p_radps, q_radps, r_radps, airspeed_mps, alpha_rad, beta_rad, mach, nx, ny, nz, nz_onset_per_s, elevator_rad, aileron_rad, rudder_rad, throttle, elevator_cmd_rad, aileron_cmd_rad, rudder_cmd_rad, power_percent, thrust_n, mass_kg, flags, mode`.
  `flags` is an integer bit mask; the header maps bit numbers to stable flag names. `mode` uses a stable string map in the header. Hold both as STEP. Heading, pitch, and bank can be reconstructed from orientation, so omit duplicate Euler channels.
- **Flags:** export current flags, not only sticky flags. Events carry the history.
- **Unavailable data:** leave future pilot, fuel, structural, and weapon channels absent and name them. Do not write zeros that imply measured values. `entities` is an empty list initially; DF-6 onward can add typed entities.
- **Versioning:** v1 reader requires format name and exactly version 1.0, and rejects unknown fields. Adding optional fields increments the minor version; changing meaning of an existing field requires a new major version. Freeze the exact compatibility policy in Cycle 362.
- **No creative edits:** camera shake, retiming, and other shot changes remain outside the take.

A mesh authored in glTF's default axes (+Z forward, +Y up, −X right) maps to the recorded body frame by `(X, Y, Z) = (z, y, −x)`, a +90° rotation about Y [C]. The consumer applies this as a child rotation after the recorded orientation: `q_render = q_recorded × q_mesh`. Meshes already authored in the nim-physics body axes need no correction.

### 4.2 Clock and events

Require a positive integer `hz` dividing 48,000, a positive integer `every`, and fixed substep count. When recording, every advancing step must receive exactly `T(1) / T(hz)` and the attached substep count. Reject a mismatch before advancing, so the world and take do not diverge. A nonpositive finite dt remains a no-op. DF-1b attaches only before the first step; require an initial world. Cycle 362 should verify how to detect that a world has already stepped before aircraft were added.

For outer step `n`, `tick = n × (48000 / hz)`. For substep `j` (1-based), the exact detection time is `((n−1) × substeps + j) / (hz × substeps)` seconds. If `48000 mod (hz × substeps) = 0`, also store this as an exact integer tick; otherwise leave that optional field null and retain the integer substep information. At 60 Hz with 4 substeps, an outer step is 800 ticks and a substep is 200 ticks.

Event fields:
`{seq, tick, step, substep, detection_tick, phase, kind, actor, target, position, magnitude, detail}`.

- `tick` is the end-of-outer-step synchronization time used by existing takes, except initial and between-frame edits, which use the current completed step time.
- `detection_tick` gives the more precise substep time when available. Contacts remain stamped at the outer-step end; do not invent a CCD time of impact.
- Order: step, phase, substep, actor order, event kind, then target. Use a fixed order within each phase. For substeps, schedule application at the beginning precedes flight evaluation and contact collection at the end. Assign contiguous global `seq` after sorting each committed step.
- Phases: initial, boundary edit, substep, frame-end contact, fault. A boundary edit belongs to the following interval and is written when the call occurs. For sorting, associate each boundary edit with the upcoming step and place it before that step's substeps, while retaining the current completed time as its timestamp.

Initial event kinds:
- `take_start`, `take_end`, `aircraft_added`, `aircraft_removed`.
- `command_applied`: schedule index, requested time as seconds, and the applied mode and controls. Include whether the command was clamped. Emit when the cursor advances inside `beginFlightSubstep`.
- `control_changed`: successful manual `setControls`, `setAutopilot`, and `setFlightSchedule`.
- `flag_begin`, `flag_end`: transition of each current flight flag, checked every substep. At attachment, emit begins for flags already present.
- `g_spike`, `g_spike_end`: configurable thresholds [P]. Proposed default levels: enter at nz = 3 and 5, leave 0.25 g below each level. These are cinematic markers, not pilot-tolerance limits; DF-3 owns the pilot model.
- `contact_begin`, `contact_hit`, `contact_end`: copy point, normal, impulse, and approach speed where available. Normalize the normal into a declared convention or preserve the original body ordering in details. Emit a separate event for each aircraft if two aircraft contact each other. Omit periodic persistence events. Sort by actor id, counterpart, and remaining contact fields.
- `external_edit`: when the existing checkpoint comparison detects an external body edit. The reader must not smoothly interpolate across that discontinuity.
- `simulation_fault`: only in an explicitly requested partial file.

`nz_onset_per_s` is the difference between successive substep load factors divided by the nominal substep duration, with zero at the initial sample. Save the latest value. It is a telemetry derivative, not a new physical force.

Later slices append string kinds (G-LOC, creak, stall, flare pop, seeker loss and its reason) without changing the event envelope. DF-1b itself writes a working event stream, not just an empty stub.

### 4.3 Capture, faults, and determinism

- Store recorder data in a separate world field, disabled by default. Attach after creating initial aircraft. Capture automatically added aircraft as well.
- Detect substep events serially after flight evaluation, outside worker races; if team workers later evaluate flight, merge results in slot order.
- Keep a pending buffer for the current outer step. Collect contacts after the committed pose and finalize the recorder only when `guardedWorldStep` returns success. Preflight failures also need to mark the take faulted if they latch a fault.
- If a non-rollback step faults, discard that step's pending samples and physical events, retain the previous committed state, and stop recording. Default finalization fails. An opt-in partial export writes `status: "faulted"` and a fault event.
- Rollback restores the recorder to the pre-step marker, including detector and onset state. A successful retry then produces the same take as an uninterrupted run.
- Recorder overflow is an error: mark the recorder incomplete and refuse a complete take. Never silently drop events. Recorder errors do not alter physics.
- Recording does not feed back into forces or controls. Disabled recording preserves DF-1 hashes. Enabled recording must also leave physics hashes unchanged; exclude recorder buffers from `worldStateHash`.
- Allocate buffers up front when a capacity is given. Measure allocations during the build.

**Provenance.** Accept the compile-time `sourceRevision` used by nim_animation or an explicit caller revision. Require 40 lowercase hexadecimal characters; reject conflicting values. Record a dirty flag. The library cannot prove that an arbitrary binary matches a supplied revision, so document this as caller-provided metadata. Production film takes should reject dirty builds at the consumer.

**Fingerprints and serialization.** Encode typed initial inputs with length-prefixed strings and field names: aircraft ids, datasets including provenance, initial poses and controls, schedules, environment, gravity, clock, frame metadata, and recorder settings. Label the algorithm in the file. FNV-1a is a change detector, not a security hash. Allow the caller to embed the original plan and its externally computed SHA-256, so the existing consumer can compare the plan with the scene. CRC-32C likewise detects only accidental corruption.

Write fixed key order, compact UTF-8 JSON, and one final newline. Exclude wall time, output paths, and kernel counters. Save 64-bit hashes as strings. Proposed: preserve finite signs in the take so saved scalar values round-trip, while continuing to hash with existing conventions. Integer ticks above 2⁵³−1 are rejected.

Serialize completely before touching the destination. Write a temporary file beside the destination and rename it over the destination only after success. The reader validates version, expected revision, optional expected plan, frame conventions, channel layout, finite values, unit quaternions, strictly increasing ticks, aircraft intervals, event order, and row lengths, with size limits.

**Playback.** Default position interpolation is linear, matching the existing player. Optional declared cubic Hermite uses recorded world velocities:
`p(u) = (2u³−3u²+1)p₀ + (u³−2u²+1)h v₀ + (−2u³+3u²)p₁ + (u³−u²)h v₁`, where `h` is the interval in seconds.
Use shortest-arc SLERP for orientation, linear interpolation for continuous telemetry, and STEP for modes and flags. Exact samples return stored values. Across external edits, hold the previous value until the edit and then use the new value, or reject the interval; Cycle 362 should freeze one behavior.

## 5. FLGT snapshots and rollback [P]

This is the second part of Slice 91. If the build cannot finish both, land and verify the export first; do not present snapshots as available.

- Add `ssFlight` bit 23 and `FLGT` rank 32; raise `NumChunkRanks` to 33. Follow `dynamics/snapshot_flex.nim`. Update both unsupported-subsystem predicates.
- Embed aircraft datasets, deduplicated by content, so fresh-process continuation is self-contained. Verify recomputed digests. Save environment, float64 time, substep count, inactive slot generations, body generations, principal axes, installed inverse mass and inertia, engine, surfaces, commands, controller, schedules and cursors, flags, wrench, ledger, and checkpoints.
- Also save `FlightScratch.started`, which `aircraftState` reads after a step. Audit other scratch fields before deciding they are transient. Exclude or reset throughput counters consistently.
- Refuse saves during a frame. Reject mismatched precision, invalid handles, duplicate live bodies, invalid enums, non-finite values, and out-of-range cursors before changing the destination. Restoring an old snapshot without FLGT clears flight state and detaches any destination recorder.
- The existing codec normalizes negative zero. For FLGT, preserve exact finite bits by storing raw integer bit patterns through the existing integer writer, or record a negative-zero mask. Test values such as −0 explicitly. Also test continuation through a restored rigid body, because the rest of the world uses the existing codec.
- Recorder continuation: FLGT stores a small recorder cursor, configuration, and detector state. A separate self-contained continuation bundle contains the world snapshot and the complete recorder prefix. On rollback, truncate the in-memory recorder to the saved cursor. On restore into a fresh world, attach the verified bundle prefix. If a saved recording cannot be matched to a prefix, refuse continuation of that recording or clearly mark it incomplete; never silently emit a take with a gap.
- A restored world without its recorder prefix may still continue physics if the caller explicitly detaches recording. Verify prefix identity using lengths and a fingerprint.
- Keep recorder history out of per-step rollback checkpoints. Reuse stored datasets where profiling shows that encoding all aircraft tables on every rollback step is costly.

## 6. Cartograph

Both `.cartograph/library` and `.cartograph/departments` were already linked. Searched current `widget.json` files (76 including department copies, excluding history). The only department is woodworking; no relevant department widget was found.

| Widget | Fit for Slice 91 |
|---|---|
| `universal-quat3d-nim` 1.0.0 | Direct: `slerp`, `nlerp`, `dot`, `norm`, `normalize`, and `rotate`. Import from existing `cg/universal_quat3d_nim/src/...`. |
| `universal-binary-codec-nim` 1.0.0 | Direct for FLGT chunks, snapshots, recorder bundles, and CRC-32C. Account for normalization of negative zero. Not needed for the default JSON film take. |
| `universal-fp-state-hash-nim` 1.0.0 | Direct for typed input fingerprints and recorder-prefix checks. Normalizes signed zero. |
| `universal-finite-check-nim` 1.1.0 | Direct: reject non-finite samples and events before JSON conversion. |
| `universal-pair-events-nim` 1.0.0 | Useful if implementation tracks contact pairs itself. Existing world contact buffers already provide begin, hit, and end events, so avoid duplicate contact tracking. |
| `universal-gen-arena-nim` 1.2.0 | Existing generational body handles; use them to identify slots and detect stale aircraft. |
| `universal-bench-stats-nim` | Existing allocation and benchmark measurements for recorder overhead. |
| `universal-radix-sort64-nim` | Possible ordering helper; a small event buffer can use a deterministic comparison sort. Not essential. |
| `universal-acoustic-probe3d-nim` 1.4.0 | Optional later for listener-dependent propagation delay. Do not apply delay to authoritative event ticks. |
| `universal-variable-mass3d-nim`, `universal-inertia3d-nim` | Later fuel-burn work, not required for export. |

The checked local copies of quat3d, binary-codec, pair-events, and fp-state-hash have the same source as the current library. No existing widget provides a general JSON flight take or clocked event stream. After the build, extract a generic tick-based event stream and, if reusable, a sampled-track writer/reader into Cartograph, importing the extracted widget from `src/`. No Cartograph files, deployments, releases, or merges were changed.

## 7. Draft test plan [P]

Run all gates in float32 and float64. Use public world `step`, `tryStep`, `stepParallel`, and rollback APIs for integration tests.

| Gate | Test | Pass criterion |
|---|---|---|
| T1 Clock | 30, 60, 120, and 240 Hz; reject 0, negative, and 144 Hz. Change dt or substeps mid-take. Pass zero dt. Run until a nonmultiple final step. | Exact integer ticks; invalid configuration rejected before advancing; zero dt creates nothing; initial and final samples present once. |
| T2 Coordinates and round trip | Identity; headings 0, 90°, 180°; combined pitch and bank; nonzero wind. Compare body forward with expected world direction. | Body axes match note 368; exported quaternion is aerodynamic, not principal. Saved numeric channels round-trip to original T bits, subject to chosen zero convention. |
| T3 Observations | Run identical worlds with recorder disabled and enabled. | Every compared world hash equals the corresponding disabled run. Unrecorded DF-1 golden hashes remain unchanged. |
| T4 Substep events | Create a flag transition that begins and ends between saved samples, using a direct-control test or detector fixture plus a real world case. Set command exactly on a substep boundary and just after it. | Both transitions appear at the correct substep; command application matches the actual cursor change. Multiple tied events have stable order. |
| T5 Hysteresis | Feed threshold values equal to entry and exit levels, oscillating values, and multiple levels. | One enter and one exit per excursion; no repeated events while held. |
| T6 Contacts | Drop or fly an aircraft into a static surface; use two aircraft contacting each other. Compare serial and team runs. | Contact events match world buffers; no periodic persistence events; canonical order independent of input order. |
| T7 Lifecycle | Remove B, add C into the reused slot, then remove all aircraft and continue stepping. | Distinct ids; tracks end correctly; clock continues; no interpolation across removal. |
| T8 Faults and limits | Inject NaN/Inf, strict-envelope fault, pre-step fault, and event/sample overflow. Attempt to overwrite an existing file with a failed write. | No non-finite JSON; complete export refused; optional partial file marked faulted; previous destination unchanged on serialization failure. |
| T9 Reader validation | Wrong version or revision, changed plan, unknown field, duplicate ids, truncated rows, zero quaternion, decreasing ticks, unordered events, oversized counts. | Each invalid file rejected with a clear error. |
| T10 Playback | Constant linear motion; circular motion; quaternion sign flip; exact endpoints; queries outside range; external edit. | Linear motion exact within rounding; Hermite error decreases with sampling; q and −q give equivalent rotations; out-of-range queries rejected. |
| T11 Determinism | Serial, parallel-team, and fresh-process reruns at the same precision. Mutate one initial input at a time. | Byte-identical take for identical inputs and metadata; each changed input changes the fingerprint. Compare f32 with f64 by tolerance, not bytes. |
| T12 Snapshots | Save before first step, after one step, and between controller ticks; restore into a fresh world. Include custom aircraft data, removed slots, and −0 values. | Continued world hashes, telemetry, and reconstructed take match the uninterrupted run. Corrupt snapshots fail without changing destination. Old snapshots without FLGT remain readable. |
| T13 Rollback | Force a fault after substep events were generated; use both rollback entry points; repair and retry. | No abandoned event remains; cursor and detector state restored; retry matches reference. Measure checkpoint size over time. |

Performance budget: record file size, peak memory, simulation time, and serialization time separately. Add a small number of test files because of OQ-DF-24; combine related gates rather than creating many compilation units. Do not commit generated take files.

## 8. Revised slice scope [P]

**Slice 91 / DF-1b:**
1. `flight/events.nim`, `flight/track_export.nim`, optional world recorder, reader and playback helper, and `examples/f16_flight_take.nim`. Keep the old DF-1 diagnostic writer for regression tests.
2. `dynamics/snapshot_flight.nim`, FLGT persistence, rollback, and recorder continuation.

**Then DF-2:** post-stall and thrust vectoring, because this is the Dogfight Blocking bot's first blocked maneuver.

**Later DF-1c:** fuel burn and runtime mass/inertia changes, climbing-turn trim, legacy elevator extrapolation and 3-D tables, `FlightWorld` facade, and threaded flight evaluation. Preserve the remaining relative order from note 368. This is a scope recommendation for Cycles 361–362 to review.

The DF-1b build report must name the exported example path, schema version, and commit so Dogfight Blocking can be told when the handoff is usable. nim-physics owns the writer and format; nim_animation owns its baker wrapper and reader.

## 9. Proof-of-viability scene: 90 s two-aircraft fjord-approach rehearsal

Two F-16s fly a 90 s formation and break maneuver at low altitude, with no claim to post-stall behavior:
- 0–10 s: A and B start trimmed at 160 m/s, 250 m altitude, separated laterally by 100 m, heading north. Constant crosswind (0, 0, 5) m/s.
- 10–30 s: climb to 600 m.
- 30–45 s: A makes a 3 g left turn while B makes a 3 g right turn, separating the pair.
- 45–60 s: both recover to wings level; B advances throttle and accelerates.
- 60–75 s: both descend toward 350 m.
- 75–90 s: A remains in level flight. At about 80 s, B is retired from the take with `removeAircraft` to test visibility changes. Choose retirement between outer steps.
- Include a separate optional contact variant, or a third aircraft C that starts 40 m above a broad static platform and descends into it, so the same take contains real contact events. Keep C well away from A and B.

These maneuver parameters are [P] and need trimming in the next research wake. If a 75–90 s removal is undesirable for the film-like main run, B can remain airborne and a dedicated lifecycle test covers removal.

Run 5,400 outer steps at 60 Hz with 4 substeps through public `step()` and `stepParallel()`, in both f32 and f64. Use the DF-1 setup of distant contacting boxes and `soColoredScalar` to ensure the team kernel actually runs. Save a default 60 Hz take and, in the same run or a repeated run, compare against a 30 Hz recording.

Checks:
- Final and periodic world hashes match an unrecorded run; A and B stay airborne above 150 m and within the DF-1 envelope.
- Each aircraft has 5,401 samples in the 60 Hz main run if present throughout.
- Every scheduled command produces one event at the first applicable substep.
- Compare playback against every committed outer-step pose. Proposed 60 Hz limits: position error ≤ 0.02 m and orientation error ≤ 0.1° for A and B outside impacts [P]. Record 30 Hz errors as well.
- Event sound mapping: convert each event tick directly to a 48 kHz audio sample index and verify equality.
- At 37.5 s, save a snapshot and recorder bundle, restore into a fresh world, and continue to 90 s through the real step API.
- Independent reruns produce byte-identical files at the same precision. Query the loaded take at two different camera/shutter schedules and confirm samples at shared times agree.
- Report f32/f64 differences, file bytes, memory, and timing. DF-1's 180 s baseline took about 0.37–0.97 s per run (note 369), so the main cost may become JSON writing.

## 10. Next research questions

Cycle 361 should prototype the recorder hooks and verify substep event detection, post-step fault handling, and snapshot restoration, including signed zeros. Cycle 362 freezes the schema and API. Open questions added: OQ-DF-25 through OQ-DF-28.

## 11. Sources

Retrieved during this wake on Jan 1, 2027, Central time. Branch-based source links refer to the versions retrieved then.

- **S1.** Khronos Group, glTF 2.0 Specification, "Coordinate System and Units", node transforms, and "Animations". https://raw.githubusercontent.com/KhronosGroup/glTF/main/specification/2.0/Specification.adoc
- **S2.** T. Bray, RFC 8259, *The JavaScript Object Notation (JSON) Data Interchange Format*, December 2017, §§4 and 6. https://www.rfc-editor.org/rfc/rfc8259.txt
- **S3.** JSBSim source: `src/models/FGOutput.cpp`, `src/input_output/FGOutputType.cpp`, `src/input_output/FGOutputTextFile.cpp`. https://github.com/JSBSim-Team/jsbsim/tree/master/src
- **S4.** FlightGear, *Flightgear recordings*, `docs-mini/README-recordings.md`. https://gitlab.com/flightgear/flightgear/-/raw/next/docs-mini/README-recordings.md
- **S5.** Jolt Physics, `Jolt/Physics/StateRecorder.h`. https://github.com/jrouwe/JoltPhysics/blob/master/Jolt/Physics/StateRecorder.h
- **S6.** Jolt Physics, *Architecture*, "Deterministic Simulation" and "Rolling Back a Simulation". https://github.com/jrouwe/JoltPhysics/blob/master/Docs/Architecture.md
- **S7.** MuJoCo, simulation programming documentation, state and integration-state section. https://github.com/google-deepmind/mujoco/blob/main/doc/programming/simulation.rst
- **S9.** CesiumJS, `SampledProperty.js`. https://github.com/CesiumGS/cesium/blob/main/packages/engine/Source/DataSources/SampledProperty.js
- **S10.** MCAP Format Specification, message records. https://mcap.dev/spec
- **S11.** Academy Software Foundation, OpenTimelineIO README. https://github.com/AcademySoftwareFoundation/OpenTimelineIO
- **S12.** Ken Shoemake, "Animating rotation with quaternion curves", *ACM SIGGRAPH Computer Graphics* 19(3), 1985, pp. 245–254. https://doi.org/10.1145/325165.325242 (bibliographic metadata retrieved from Crossref; full paper not read).
- **S13.** Glenn Fiedler, "Fix Your Timestep!" https://gafferongames.com/post/fix_your_timestep/
- **S14.** A. Rundgren, B. Jordan, S. Erdtman, RFC 8785, *JSON Canonicalization Scheme (JCS)*, June 2020. https://www.rfc-editor.org/rfc/rfc8785.txt
- **S15.** Ulf Adams, Ryu README, citing PLDI 2018, https://dl.acm.org/citation.cfm?doid=3296979.3192369. https://github.com/ulfjack/ryu
- **S16.** JSBSim, `src/models/FGMassBalance.cpp` and `aircraft/f16/f16.xml`. https://github.com/JSBSim-Team/jsbsim/tree/master/src/models

The FlightGear wiki returned HTTP 403, and a Debian source page returned a browser check; neither was used. The FlightGear project's GitLab copy was used instead.
