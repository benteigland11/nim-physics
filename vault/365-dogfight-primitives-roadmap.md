# 365 — Dogfight physics primitives: research and roadmap (DF-1..DF-12)

**Written:** Jan 1, 2027, ~8 PM CT, as planning work outside the 3:1 loop. No engine code changed.
**Requested by:** Ben, via Grok Bot: for the next couple of days, focus nim-physics on the physics primitives for the new nim_animation dogfight film.
**Inputs read:** the research page "Terrain dogfight research for nim_animation" (canvas 1661e1dd), the engine source listed in §2, the Cartograph widgets in `cg/`, the public nim-animation checkout `/workspace/nim-animation-public` (HEAD `bd60fd7`), and the Scene Director transcript (see §3.3).

Labels used below: **[V]** means I checked it against the source this session. **[K]** means it is standard published knowledge that I did not re-open this session, so check it before relying on the exact number. **[U]** means unverified or a placeholder. **[P]** means a plausible parameter we chose, not published data.

---

## 1. Goal and pipeline rules

Build the physics primitives for a fictional 2v2, F-22 vs Su-35, in Geirangerfjord, Norway. The fjord walls rise up to 1,400 m from the water, and a free 1 m DEM exists (Kartverket national detailed elevation model, CC BY 4.0, hoydedata.no; the research page says the 1 m model covers surveyed projects and the 10 m model covers the whole country). The film runs about 50–60 s. Its beats, from the research page:

1. Masked approach (0–8 s).
2. Late merge (8–14 s).
3. Helmet-cued AIM-9X, defeated by flares plus a bank behind a spur (14–22 s).
4. Rate fight turning into a radius fight (22–32 s).
5. Fjord chase (32–42 s).
6. Su-35 Cobra forces an overshoot (42–49 s).
7. F-22 reverses with thrust vectoring; gun or AIM-9X finish (49–58 s).

Primitives Ben asked for:
1. 6-DOF flight dynamics with lift and drag, post-stall behavior and thrust vectoring, good enough for a Cobra and a vectored reversal.
2. Pilot G: G over time, onset rate, and grey-out/G-LOC thresholds.
3. Structural integrity: airframe load and stress against limits, down to audible creaking, exposed as events.
4. Weapons: guns, missiles (seeker, guidance, motor burn), flares and countermeasures, and terrain collision and line-of-sight masking.
5. Damage: hit and impact damage to airframes, feeding the structural model.

Pipeline rules (already decided by Ben):
- **The sim comes first and is the source of truth.** Filmmaking layers on top of the locked sim. Any creative cheat is declared separately, per shot, and never written back into the sim.
- **Everything is deterministic,** so every camera angle sees the same take.
- **Hero assets and physics are high fidelity.** The physics gets sorted out in gray clay first.
- **Sim events** (impacts, creaks, G spikes, flare pops) are stamped on the sim clock, so sound syncs automatically.
- **Project rule (Dec 31):** every build proves itself in a realistic scene it designs for what it adds or fixes. The scene runs for a realistic duration through the real `step()` API, in f32 and f64, with deterministic reruns.

"Trivial to run a flight sim and then render on top" means following the handoff nim_animation already uses (§3): a plan file goes in, a baker runs the sim once, and a baked take plus event log comes out for the renderer to read.

---

## 2. What the engine already has (inspected)

| Need | Existing piece | Notes |
|---|---|---|
| Atmosphere | `cg/universal_aerodynamics3d_nim` `evalIsa1976` (US Standard Atmosphere 1976, troposphere and lower stratosphere, clamped to [−1000, 20000] m), `sutherlandViscosity` | Exported by `fields/aerodynamics.nim`. Covers the fjord altitudes (0 to about 2 km). |
| Aero coefficients | `evalAirfoil360` (attached branch plus Viterna–Corrigan 1982 post-stall, mirrored reversed flow), `finiteWingLiftSlope`, `stepWagner` (unsteady lift), ground effect | Strip-theory lifting surfaces with a tail (`addLiftingSurface`). `examples/flight_dynamics.nim` flies a 6-DOF glider phugoid. There is no fighter table model, no sideslip/lateral-directional set, and no Mach dependence. |
| Rigid 6-DOF | `PhysicsWorld[T].step`, `rotation_dynamics.nim`, symplectic integrators | Bodies can carry added forces and torques through the aero system each substep. |
| Thrust vectoring / gimbal | `variable_mass.nim` `vmGimbalStep` (rate- and angle-limited gimbal), `vmThrustMoment`, `world_variable_mass.nim` pitch/yaw gimbal | Rocket gimbal from Slice 72. The rate/angle limiter and thrust-moment math can be reused for nozzles. Rockets burn propellant; a jet's mass change is small, so the flight core can use a simple fuel-burn mass. |
| Terrain | `collision/heightfield.nim` (`HeightField[T]`, `raycastHeightField`, `toStaticTriMesh`), `world.createHeightFieldBody`, `static_bvh.nim` `raycastTriMesh` (Woop watertight), `world.raycast`, `world` sweep query (line ~1470, rotational sweep against convex, trimesh, heightfield and compound) | No DEM file loader (no GeoTIFF/HGT/ASCII reader). Heightfields are single-valued, which fits terrain. Water is a flat plane. |
| Fast projectiles | CCD path in `world.nim` (`ccdTriggered`, `ccdBodyToi`), `rotational_ccd.nim`, bullets example `examples/ccd_bullets_spinning_walls.nim` | Useful for terrain impacts. Gun rounds and missiles are better handled as kinematic projectiles with segment raycasts (§5, DF-6/DF-7). |
| Events | `contactEvents(w)` with begin/persist/end and `hitEvents` (`ContactHitEvent`, used by nim_animation's baker) | Contact events only. There is no general sim-event stream with typed flight/weapon/pilot events. |
| Snapshots | `dynamics/snapshot.nim` plus per-subsystem snapshot files | A flight subsystem would need its own snapshot section to keep rollback coverage. Not required for baking, which reruns from the plan. |
| Determinism | `detlibm` (Slice 79: bundled OpenLibm float64 elementary functions, so results match across machines), `determinism.nim` `StateHasher`, `-ffp-contract=off` | float32 libm stays platform-dependent. Bake in float64 (nim_animation's bakers already simulate in float64). |
| Structure | `flex/flex_body.nim` and `beam_fe3d.nim` (Slice 88 floating-frame beams, modes, prestress) | Optional later: wing bending modes for visible flex and creak timbre. The first structural model can be quasi-static (§5, DF-4). |
| Break-up | `fracture/brittle_fracture.nim` (convex Voronoi fracture) | Optional for a destroyed airframe breaking up. |
| Sound-facing | `fluid/acoustic_probes.nim` (retarded-time probes), `reverb_enclosure3d.nim` | Optional: propagation delay and fjord echoes could be computed by the sim or left to nim_animation's sound side. See OQ-DF-9. |

Cartograph: `/workspace/nim-physics/.cartograph/library/` holds no `widget.json` files. The project's installed widgets are the 67 directories under `cg/`, and I searched those plus the other widget manifests on the box. **Found and reusable:** aerodynamics3d (ISA, polars), heightfield3d, static_bvh3d, rotational_ccd3d, thin_shell_ccd, variable_mass3d (gimbal), beam_fe3d, convex_fracture3d, pair_events, binary_codec, fp_state_hash, symplectic_integrators, rigid_rotation, quat3d, curve_validation (reference-curve error metrics, handy for comparing against published curves), finite_check, acoustic_probe3d, reverb_enclosure3d. **Not found:** atmosphere beyond ISA, guidance/proportional navigation, missile or seeker models, pilot physiology, fatigue/structural loads, DEM readers, flight-track formats. nim_animation's own `cg/` has `universal_engine_acoustics_nim` (procedural engine sound with physical Doppler pass-by), which matters for sound keyed to sim events.

---

## 3. How nim_animation consumes simulations today

### 3.1 Existing bridge (read-only inspection of `/workspace/nim-animation-public`)
- nim_animation **does import nim-physics today**, but only inside separate baker executables. `physics/README.md`: "The renderer never links nim_physics."
- `physics/build.sh` clones or uses a nim-physics checkout, exports **only the committed `src` and `cg` trees at a pinned commit** (`git archive`), and builds `bake`, `ragdoll` and `drive` with `-d:release --passC:-ffp-contract=off -d:sourceRevision=<sha>`. The pin in `physics/revision` is `f1b9cb863e88927c57ac8680e2b5a3a88df8ec46` (the Dec 28 push).
- Flow: a Sculpt scene writes a plan JSON (`sculpt/rigid.nim` `writePlan`), the baker simulates it and writes a take JSON, and the renderer reads the take (`readRigid`). The reader rejects a take whose version or revision differs from the pin, whose embedded plan differs from the scene ("scene changed, rebake"), or that has missing or non-finite poses.
- **Clock:** 48 kHz audio ticks. `rigidScene` requires `48000 mod hz == 0`, so fixed steps land exactly on ticks. Hit times "mark the end of the simulation step containing the contact. Use the same time map for both sound and image."
- **Take contents:**
  - Rigid: `rows` of 7 float32 values per body per step (position plus xyzw quaternion), and `hits` with step, body pair, point, normal, impulse and approach speed.
  - Drive (car): flat float rows (position, rotation, velocity, yaw rate, steer, per-wheel slip and load) saved every `every` steps, plus a plan fingerprint.
  - Ragdoll: rows plus per-row contacts (`Touch`), ground gouges and joint snaps.
- Pose lookup between samples: linear position and shortest-arc SLERP.
- Coordinates: SI units, Y up, xyzw rotations. The car baker converts Sculpt's +Z forward to the solver's +X internally.

### 3.2 What exists for flight
- nim_animation aircraft (the SR-71 film) follow **authored paths, not forces**. The research page lists `flightprofile.nim` (NASA climb schedule) and `turn_path.nim` (coordinated turn at a set bank). `src/sculpt/flight.nim` in the public checkout is a soaring raptor model, unrelated.
- The research page lists as missing: a force-based flight model, terrain collision and clearance for aircraft, air-combat pursuit logic, and weapons and damage.
- The SR-71 survey already loads real elevation: a 1280×1280 grid of 16-bit elevations in metres from Mapzen Skadi, in `references/canyon.z`. That checkout is on Ben's Fedora machine and was not on this box, so I could not inspect the loader.

### 3.3 Scene Director transcript
The transcript for agent 906b996c-… that I can read covers Dec 29 work (the "no hands" passenger film). Searches for "nim-physics", "physics", "sim", "import" and "dogfight" found no discussion of the dogfight pipeline or of flight simulation. So the consumption model above comes from the repository, not from the Scene Director's own statements. `/workspace/dogfight-modern/` holds the research extracts behind the page (Wikipedia text, P-1289 manual text, Kartverket page).

### 3.4 Proposed handoff: `flight` baker, flight plan, flight take
Mirror the drive/ragdoll pattern so the Scene Director adds one baker and one reader, and nothing else changes:
1. **Plan** `flight_plan.json`, written by the scene: clock (`hz`, `every`, duration in ticks), aircraft list (parameter-set name, start pose, velocity, fuel), pilot command tracks (time-stamped stick, throttle, and discrete actions such as Cobra trigger, flare program, fire gun, launch missile, helmet cue direction), weapons and flare loadouts, terrain reference (DEM tile file plus hash, origin, water level), wind, and seed for deterministic dispersion.
2. **Baker** `physics/flight.nim` (new, built by `physics/build.sh` like `drive`): builds a `FlightWorld[float64]`, runs `step()` at `hz`, records every `every` steps.
3. **Take** `flight_take.json` (JSON like the others; a binary form via `binary_codec` is optional later):
   - Header: format version, nim-physics revision, plan fingerprint, terrain hash, precision, tick rate.
   - Per aircraft, per saved tick: position, quaternion (xyzw), velocity, body rates, angle of attack, sideslip, Mach, calibrated airspeed, load factor nz and ny, G onset rate, pilot state (clear, grey-out, blackout, G-LOC, recovering), control surface deflections (stabilator, aileron/flaperon, rudder, leading-edge flap), throttle, afterburner level, nozzle deflection(s), fuel, structural load ratio per station, damage state.
   - Per missile, flare and round: position, orientation, motor state, seeker state, target id.
   - **Event stream**, ordered by (tick, sequence): `{tick, step, kind, actor, target, position, magnitude, detail}`. Kinds include g_spike, greyout_onset, blackout_onset, gloc_onset, gloc_recover, creak, overstress, overlimit, buffet_onset, stall_onset, cobra_peak, terrain_impact, near_terrain, gun_fire, round_hit, missile_launch, motor_burnout, seeker_lock, seeker_lost, flare_pop, decoy_switch, missile_hit, missile_miss, damage, structural_failure. The tick is the 48 kHz tick of the step end, matching the existing hit convention. Events that happen inside a step (terrain impact time of impact) also carry a fractional offset if sound needs it.
4. **Render:** the player mounts each aircraft mesh with the take pose at each shutter time, drives control surfaces, nozzles, afterburner and vapor from the recorded channels, and scores sound from the event stream. Per-shot creative cheats (time remapping, camera shake) live in the shot layer and reference take ticks.

Ownership: nim-physics owns the simulation, the take writer and the format spec. nim_animation owns the plan authoring API, the baker wrapper and the reader. This roadmap does not modify nim_animation.

---

## 4. Sources and data

### 4.1 Flight dynamics
- **NASA TP-1538**, Nguyen et al., "Simulator study of stall/post-stall characteristics of a fighter airplane with relaxed longitudinal static stability," December 1979. NTRS 19800005879. [V: title and date confirmed through the citing code; the PDF itself did not download here (NTRS connection failed, archive.org returned an error page).]
- **Stevens & Lewis, *Aircraft Control and Simulation***, which carries the F-16 model built on TP-1538 data. [K]
- **Caltech/Murray F-16 Fortran model** `f16_deq.f` [V: downloaded]. It states: "coefficients for the F-16 based on wind tunnel data from NASA TP 1538, December 1979." Geometry: S = 300 ft², b = 30 ft, c̄ = 11.32 ft, reference CG 0.35 c̄. **Table range: −10° ≤ α ≤ 45°, −30° ≤ β ≤ 30°.** It includes engine idle/military/maximum thrust tables against altitude and Mach, and engine power lag. Saved at `/workspace/nim-physics-dogfight-plan/f16_deq.f`.
- **JSBSim F-16A model** `aircraft/f16/f16.xml` [V: downloaded], GPL, cites NASA TP-1538 and the Murray model. Useful as an independent cross-check implementation, not as a code source to copy (license).
- **Consequence:** the reduced Stevens–Lewis F-16 tables stop at 45° angle of attack. **Update (note 366):** NASA TP-1538 itself, obtained from Internet Archive in cycle 356, tabulates data over −20° ≤ α ≤ 90° and −30° ≤ β ≤ 30° [V]; DF-2 should consider digitizing it. A Cobra goes to about 90–110° [U: exact peak depends on the aircraft and entry speed]. Beyond 45° we need either published high-α data or a clearly labeled extension.
- **High-α sources to pull in DF-2 research:** F-18 HARV flight data (NASA, post-stall to about 70°) [K]; X-31 post-stall and thrust-vectoring flight tests (NASA) [K]; Viterna–Corrigan flat-plate post-stall model, already in aerodynamics3d [V: present in code].
- **Cobra kinematics:** SAE 901001, "An Analysis of the Su-27 Flight Demonstration at the 1989 Paris Airshow" [V: exists; content not read]. Wikipedia "Cobra maneuver" [V: extract in dogfight-modern]: the nose rises to vertical or slightly past, the aircraft acts as a full-body air brake, altitude stays nearly constant, and it needs post-stall stability and pitch control. It is mainly an airshow maneuver, never verified in real combat, but used in mock dogfights.
- **Thrust vectoring:** F-22 nozzles move ±20° in pitch, scheduled by the flight control computer (Simple Flying) [V]; research page agrees (±20°, trimmed α over 60°). Su-35: canted nozzles give pitch, roll and yaw (research page, Wikipedia) [V: page].
- **Turn performance reference:** F-16 chart quoted on the research page (The Aviationist): about 20°/s instantaneous at 430–450 kt and 9 g, radius 2,500 ft; about 14°/s sustained at Mach 0.65–0.75. [V: as stated on the page]
- **Atmosphere:** U.S. Standard Atmosphere, 1976, NASA TM-X-74335 [V: NTRS listing exists].

### 4.2 Pilot G
- **Whinnery & Forster, "The +Gz-induced loss of consciousness curve," Extrem Physiol Med. 2013;2:19** [V: abstract read]. Based on 888 centrifuge G-LOC episodes. Onset rates ≥ 1.0 G/s: mean time to G-LOC 9.10 s, independent of onset rate. Rapid onset to ≥ +7 Gz: mean 9.65 s. Minimum +Gz threshold for G-LOC: **+4.7 Gz**. Gradual onset ≤ 0.2 G/s: mean 74.41 s. No G-LOC earlier than 5 s.
- **FAA AC 91-61** [V: read]: grey-out is a graying of vision from reduced blood flow to the eyes; blackout is complete loss of vision with consciousness maintained; G-LOC follows. In some centrifuge studies 50% of pilots had blackout and loss of consciousness at the same time. After G-LOC, unconsciousness averaged 15 s, plus 5–15 s of disorientation. Historical cases: grey-out before fainting at 4.5 G (1918), blackout at a sustained 4.7 G (Doolittle, 1927), both unprotected.
- **Stoll (1956), "Human tolerance to positive G as determined by the physiological end points,"** J Aviat Med [K: citation; the curves themselves not read here]. Classic grey-out/blackout/unconsciousness tolerance curves.
- Fighter pilots wear G-suits and use anti-G straining, which raises tolerance by several G [K]. The model needs a protection offset per pilot [P].

### 4.3 Structure
- **MIL-A-8861B**, "Airplane Strength and Rigidity Flight Loads" [V: listing exists; not read]. Military flight-loads basis for limit loads.
- Limit vs ultimate: ultimate = 1.5 × limit is the standard factor [K]. Research page g limits: F-22 +9/−3, Su-35 +9.
- **MIL-STD-1530D**, aircraft structural integrity program (fatigue and damage tolerance) [K].
- Creaking: audible airframe noise comes from joints, fasteners and panels slipping under load, and from buffet. I found no published threshold tying a load fraction to audible creak. Treat the creak threshold as a **declared artistic-physical parameter [P]**, calibrated by ear with the sound department, and keep the physical load ratio as the recorded quantity.

### 4.4 Weapons
- **Zarchan, *Tactical and Strategic Missile Guidance*, AIAA** [V: listing], the standard proportional-navigation reference.
- Guns [V: Wikipedia tables]: M61 Vulcan 6,000 rounds/min, muzzle velocity 1,050 m/s (PGU-28/B). GSh-30-1 1,500–1,800 rounds/min, muzzle velocity 900 m/s. Research page: F-22 carries M61A2 with 480 rounds; Su-35 carries GSh-30-1 with 150 rounds.
- IR seekers and off-boresight [V: research page]: AIM-9X imaging IR, claimed 90° off-boresight, helmet cueing; R-73 seeker up to 40° off centerline, helmet sight.
- Flares [V: research page and Wikipedia extract]: burn as hot as or hotter than exhaust; modern seekers can discriminate flares. Flare rise/decay and intensity models exist in the IR-countermeasure literature (SPIE papers found by search; not read).
- Terrain masking [V: research page]: needs line of sight; Doppler radar adds closure-rate effects. For IR missiles, masking means terrain blocks the line of sight.

### 4.5 Terrain
- Kartverket national detailed elevation model: 1 m, CC BY 4.0 [V: Kartverket page extract in dogfight-modern; research page]. Fallback: Copernicus GLO-30 (30 m).

### 4.6 Aircraft parameter sets (clearly labeled)
Exact F-22 and Su-35 aerodynamics are not public. Plan:
- **Reference set "F-16 TP-1538"**: public tables, used to validate the core against published trim and maneuver results.
- **"F-22-like" [P]** and **"Su-35-like" [P]**: public geometry, mass, thrust and g limits from specification tables (research page), with aerodynamic tables derived from the F-16 set and reshaped with the 360° polar model for post-stall. Every derived coefficient is tagged `source: derived` in the parameter file. High-α pitch authority differs: the Su-35-like set gets stronger post-stall pitch control from its canted 3D nozzles; the F-22-like set gets pitch-only vectoring of ±20°.
- Mass, inertia, wing area and thrust values must be copied from cited public tables at build time, not invented. Where a value is missing, mark it [P].

---

## 5. Module layout proposal

New layer `src/nim_physics/flight/`, generic `T: SomeFloat`, f32 and f64, deterministic order, no per-step allocation after warm-up:

```
flight/atmosphere.nim      ISA wrapper, wind field, Mach/CAS helpers (reuses evalIsa1976)
flight/aircraft_data.nim   parameter sets, aero tables, provenance tags
flight/aero_tables.nim     multilinear table lookup, high-alpha extension, damping derivatives
flight/aircraft.nim        6-DOF aircraft state, forces/moments, engine spool, fuel mass
flight/controls.nim        control surfaces, rate limits, flight-control laws, alpha limiter, TVC mixing
flight/tvc.nim             nozzle deflection (pitch-only; canted 3D pair), thrust vector and moment
flight/pilot_input.nim     scripted command tracks, maneuver triggers, simple pursuit guidance
flight/pilot_g.nim         G history, onset rate, grey-out/blackout/G-LOC state model, events
flight/structure.nim       load factor vs limits, station load ratios, creak/overstress events, damage modifiers
flight/terrain_dem.nim     DEM tile loading into HeightField/StaticTriMesh, water plane, LOS queries
flight/weapons_gun.nim     rounds as kinematic projectiles, dispersion, drag, hit tests
flight/missile.nim         missile 6/3-DOF, motor burn phases, PN guidance, seeker gimbal and FOV
flight/seeker_ir.nim       IR seeker model, flare discrimination, lock/lose logic
flight/countermeasures.nim flare ejection, flare trajectory, burn intensity curve
flight/damage.nim          hit classification, component damage, feeds structure and aero
flight/events.nim          typed sim-event stream stamped with step and 48 kHz tick
flight/flight_world.nim    FlightWorld[T] stepping aircraft, weapons, terrain through world.step()
flight/track_export.nim    flight plan reader, flight take writer (JSON), fingerprints
```

Integration choice (OQ-DF-1; resolved in note 366 in favor of rigid bodies in `PhysicsWorld`): either aircraft are rigid bodies in `PhysicsWorld` with a flight force callback each substep (reuses contacts, CCD, raycasts, snapshots), or `FlightWorld` owns aircraft states and calls the collision world only for terrain queries. Recommendation: aircraft as rigid bodies in `PhysicsWorld`, so `step()` stays the single real API the viability scenes run through, and terrain contact/CCD come for free.

Frames: engine right-handed with gravity as a world vector; use Y up to match nim_animation. Aircraft body axes follow the aerospace convention (x forward, y right, z down) internally, converted at the boundary. Record the conversion in the format spec.

---

## 6. Slice plan (one build wake each)

Every slice: unit tests, numerical invariants, f32 and f64, deterministic rerun hash, and a realistic viability scene run through `step()` for a realistic duration, with numbers recorded in the build note. Slice numbers continue after the loop's own slices; DF ids are stable names.

### DF-1 Atmosphere and 6-DOF aircraft core, validated against F-16 data
- **Status:** landed in Cycle 359 as Build Slice 90 (`vault/369-df1-build-landed.md`). All DF-1 gates passed in f32 and f64, including the 180 s two-aircraft scene via `examples/f16_flight_180s.nim`. Only diagnostic CSV/JSON output exists; `flight_take.json` remains the first DF-1b item.
- **Frozen spec:** `vault/368-df1-spec-freeze.md` (Cycle 358); build in Cycle 359. Exact API, files, world hooks, and gates G1–G17 are defined there. Each aircraft is a rigid body in `PhysicsWorld`; serial and parallel-team stepping share flight hooks, and aircraft disable the island-parallel kernel.
- **Data:** reduced Stevens–Lewis F-16 model from Caltech Fortran, verified entry by entry against NASA DAVE-ML; mass, inertia, and geometry from NASA TP-1538 Table I. α −10°…45°, β ±30°; separate legacy and ISA 1976 atmosphere modes. Original Nim code and embedded numbers with attribution (OQ-DF-15). Boundaries default to clamp-and-flag.
- **Gates:** ISA table points; exact table nodes and 17 NASA DAVE-ML check cases; Concordia and Farré level trims; short-period mode against Concordia and labeled computed phugoid (Stevens & Lewis book values remain unverified); corrected 2, 3, 4, 6, and 9 g turns, with 4 g at 700 ft/s and 30,000 ft as the thrust-infeasible case; energy closure; determinism; adversarial sweep.
- **Scene:** two F-16 reference aircraft (reference mass and 1.15× mass), 180 s: airborne acceleration, climb, turns at 2, 3, and 4 g, descent, through `step()` and `stepParallel()`, in f32 and f64. Check traces, energy closure, no NaN, hash-identical reruns.
- **Deferred to DF-1b:** minimal `flight_take.json` export (first priority), FLGT snapshots and rollback, fuel burn, climbing-turn trim, legacy elevator extrapolation and 3-D tables, FlightWorld facade, and threaded flight evaluation. DF-1 refuses snapshots of flight worlds explicitly.

### DF-1b Flight-take export, sim-clock events, and flight snapshots
- **Status:** research started in Cycle 360 (`vault/370-df1b-flight-take-events-research.md`); planned as Build Slice 91 in Cycle 363.
- **Proposed scope:** first, opt-in recording of `flight_take.json` 1.0 with pinned revision, explicit coordinates, provenance, and substep-detected events on the 48 kHz clock; second, FLGT snapshots, exact continuation, and rollback including the recorder.
- **Proposed later DF-1c:** fuel burn, climbing-turn trim, legacy elevator extrapolation and 3-D tables, FlightWorld facade, and threaded flight evaluation move after DF-2. Confirm this split when freezing the spec in Cycle 362.
- **Gates and scene:** draft T1–T13 and the 90 s two-aircraft rehearsal in note 370, through `step()` and `stepParallel()`, in f32 and f64, with deterministic reruns.
- DF-10 extends this schema and event stream rather than introducing a new one.

### DF-2 Post-stall, thrust vectoring, Cobra and vectored reversal
- **API:** `setTvcMode` (pitch-only ±20°, canted pair), `triggerManeuver(cobra)`, high-α table extension with provenance.
- **Gates:** continuity at the 45° table edge; post-stall extension matches the flat-plate/Viterna limits at 90°; nozzle moment = thrust × moment arm × sin(deflection) within tolerance; Cobra peak α, duration and speed loss compared with published descriptions (SAE 901001 if obtainable) [U]; altitude change during the Cobra small, as described.
- **Scene:** 120 s fjord-like valley (procedural until DF-5): Su-35-like aircraft performs two Cobras; an F-22-like chaser overshoots; the F-22-like aircraft performs a vectored pitch reversal. Record α(t), speed(t), nozzle(t), pitch rate.

### DF-3 Pilot G model and events
- **API:** `pilotG(fw, id)` returns nz, onset rate, state; events g_spike, greyout_onset, blackout_onset, gloc_onset, gloc_recover.
- **Gates:** reproduce Whinnery & Forster summary points within their reported spread: no G-LOC before 5 s; mean about 9.1 s for onset ≥ 1 G/s; threshold +4.7 Gz; gradual onset much longer. Protection offset shifts thresholds by the declared amount. Onset-rate computation is step-rate independent.
- **Scene:** 180 s sequence of hard turns at 5–9 g with varied onset rates for four pilots (two per side), including one rapid 9 g pull.

### DF-4 Structural load, stress and creak events
- **API:** `structuralState(fw, id)` per station (wing root, fuselage, tail): load ratio = current load / limit load, modified by damage; events creak, overstress, overlimit, buffet_onset.
- **Gates:** nz from the accelerometer definition (specific force along body z) matches analytic pull-up nz = L/(mg); limit and ultimate ratios consistent (ultimate 1.5 × limit [K]); creak event rate monotone in load ratio; no events below the declared creak threshold.
- **Scene:** 120 s: repeated 7–9 g pulls, a Cobra (high α, low nz but high buffet), and a high-speed pull. Optional: Slice 88 beam as a wing spar to show bending modes.

### DF-5 Terrain DEM, collision and line-of-sight masking
- **API:** `loadDem[T](path, format)` (start with a simple raw/ASCII grid; GeoTIFF optional), `addTerrain`, `heightAt`, `lineOfSight(a, b)`, `clearance(id)`; events terrain_impact, near_terrain, los_lost, los_gained.
- **Gates:** LOS agrees with brute-force sampling on random rays; heightfield raycast agrees with the triangle mesh conversion; fast aircraft into a slope is caught by CCD or sweep with no tunneling; DEM hash recorded.
- **Scene:** 180 s low-level run through a real DEM tile (Geirangerfjord if downloaded, otherwise a public DEM stand-in), with LOS checks between two aircraft around a spur.

### DF-6 Guns
- **API:** `fireGun(id, duration)`, round state, events gun_fire, round_hit.
- **Gates:** muzzle velocity and rate of fire match the cited gun data; vacuum trajectory matches analytic parabola; drag slows rounds monotonically; hit detection by segment raycast catches a crossing target at closing speeds over 1 km/s.
- **Scene:** 60 s tracking gun pass: attacker fires 1–2 s bursts at a maneuvering target at 300–800 m, with terrain behind.

### DF-7 Missiles: seeker, guidance, motor burn
- **API:** `launchMissile(id, target, cue)`, `missileState`; events missile_launch, seeker_lock, motor_burnout, missile_hit, missile_miss.
- **Gates:** pure proportional navigation against a non-maneuvering target gives a straight collision course (constant LOS angle); miss distance against a step-maneuvering target follows the published PN trends in Zarchan qualitatively [K]; motor thrust phases and mass loss follow the declared motor curve; off-boresight launch within seeker gimbal limits.
- **Scene:** 90 s: helmet-cued launch at high off-boresight just after a merge, missile turns hard onto the target.

### DF-8 Flares and IR seeker countermeasures
- **API:** `dispenseFlares(id, program)`, seeker discrimination parameters; events flare_pop, decoy_switch, seeker_lost.
- **Gates:** flare trajectory with ejection velocity, drag and gravity matches analytic drag-decay; intensity rise/decay curve matches its declared parameters; seeker switches only when the declared discrimination conditions hold; deterministic flare sequences.
- **Scene:** 60 s: missile inbound, target dispenses flares and banks behind a spur; compare outcomes with and without terrain masking.

### DF-9 Damage feeding structure
- **API:** `applyHit(id, hit)`, component damage state; damage reduces lift, adds drag, lowers structural limits, can cause failure; events damage, structural_failure.
- **Gates:** damage is monotone (more hits never improve capability); damaged limits reduce proportionally to declared factors; failure events fire when load exceeds the damaged ultimate; momentum of impact impulse accounted for if rounds impart impulse.
- **Scene:** 120 s: gun hits on a wing, then the damaged aircraft pulls g and either holds or fails structurally; compare with the undamaged twin.

### DF-10 Flight-track export and event clock for nim_animation
- **API:** `readFlightPlan`, `writeFlightTake`, event stream with 48 kHz ticks.
- **Gates:** take round-trips; every event tick equals step × (48000/hz); reruns byte-identical; plan fingerprint changes when any input changes; f64 bake.
- **Scene:** re-bake the DF-2 Cobra scene and the DF-8 flare scene to takes; verify poses and events.

### DF-11 Pilot logic for beats (optional, can merge into DF-12)
- Scripted maneuver triggers plus simple pursuit (lead/pure/lag) so the beats happen without hand-keyframed paths. Gates: pursuit geometry matches analytic lead angle.

### DF-12 2v2 Geirangerfjord viability scene
- Full 60 s (or longer) 2v2 with all primitives, real DEM, all beats, f32 and f64, deterministic reruns, baked take and event log. Report beat timing against the research page outline, G traces, structural events, weapon outcomes.

Order rationale: DF-1 and DF-2 give the flight core the beats need; DF-3 and DF-4 add the pilot and structure channels; DF-5 brings terrain before weapons that need LOS; DF-6 to DF-9 add weapons and damage; DF-10 locks the handoff; DF-12 proves the whole film scene. The odd/even alternation rule (hardening vs creative) can treat DF-10 as hardening.

---

## 7. Cartograph reuse and extraction candidates
- **Reuse:** universal-aerodynamics3d-nim (ISA), universal-heightfield3d-nim, universal-static-bvh3d-nim, universal-rotational-ccd3d-nim, universal-variable-mass3d-nim (gimbal limiter), universal-curve-validation-nim (compare against published curves), universal-binary-codec-nim, universal-fp-state-hash-nim, universal-pair-events-nim (event lifecycle patterns), universal-beam-fe3d-nim (optional wing flex), universal-convex-fracture3d-nim (optional break-up).
- **Extract later:** ISA/Mach/CAS helpers if extended; multilinear aero-table lookup; proportional navigation; DEM grid loader; sim-event stream with tick stamps; flight-take writer.

## 8. Open questions
- **OQ-DF-1:** Aircraft as rigid bodies inside `PhysicsWorld` (recommended) or a separate `FlightWorld` state? **Resolved (note 366):** rigid bodies inside `PhysicsWorld`, typed flight subsystem per substep; `FlightWorld` is a facade.
- **OQ-DF-2:** High-α data beyond 45°: which published source, or a labeled Viterna-style extension?
- **OQ-DF-3:** Who downloads the Geirangerfjord DEM, and in which format? Is the 1 m tile available for the needed area?
- **OQ-DF-4:** Take format: JSON like the existing takes (recommended for consistency) or binary? Note 370 proposes JSON 1.0; binary remains optional.
- **OQ-DF-5:** Bake precision: float64 only (matches existing bakers and detlibm), with f32 kept for tests?
- **OQ-DF-6:** Pilot G model detail: threshold-plus-timer fitted to Whinnery & Forster, or a cardiovascular model?
- **OQ-DF-7:** Creak threshold: a declared parameter tuned with sound design?
- **OQ-DF-8:** Should pilot/AI logic live in nim-physics or in nim_animation as authored command tracks?
- **OQ-DF-9:** Should sound propagation delay and fjord echoes be computed in the sim event log or by nim_animation?
- **OQ-DF-10:** Snapshot coverage for the flight subsystem, needed for rollback? Proposed FLGT coverage and recorder continuation are in note 370 §5.
- **OQ-DF-11:** Ending: destructive (hit, ejection) or non-destructive (Su-35 climbs away)? The research page lists both.
- **OQ-DF-12:** Does the dogfight focus pause the normal odd/even slice alternation for the next couple of days?

## Addendum (Jan 1, 2027): split with the Dogfight Blocking bot and its asks
Ben set up a separate bot, Dogfight Blocking, to author the film's simulation and blocking in nim_animation `examples/dogfight`. Agreed split: nim-physics ships the primitives, small tests and validation; Dogfight Blocking authors the full ~90 s film take. DF-12 therefore becomes a minimal 2v2 smoke/viability test, not the film's choreography. (This note was renumbered from 364 to 365 because Slice 89's build note also took 364.)

Its asks, in priority order, folded into the slice plan:
1. **Early export (move ahead of DF-10; Note 368 assigns it first priority in DF-1b):** ship a minimal `flight_take.json` in its final schema as part of DF-1 (or right after it), including the pinned nim-physics commit and an explicit coordinate frame (axes, origin, units), plus the sim-clock event stream stub. DF-10 then extends it rather than introducing it.
2. **Terrain (DF-5):** one DEM download covering Geirangerfjord, Sunnylvsfjorden and part of Storfjorden. Document path, format, projection (e.g. EPSG:25833), local origin, water level, resolution and file hash in the vault and in the take header.
3. **Controls (DF-2 / DF-11):** fjord-waypoint following; lead, pure and lag pursuit; Cobra and vectored-reversal triggers that include the recovery phase.
4. **Continuation (DF-10):** a run can resume from an earlier run's exact saved state (engine snapshot) with bit-identical continuation, so the film stays one continuous take.
5. **Missiles (DF-7 / DF-8):** log the reason for each seeker loss (flare seduction vs terrain LOS vs gimbal/FOV), and make aircraft IR signature depend on throttle/afterburner.
Their first blocked scene is the Cobra plus F-22 reversal, so DF-1 and DF-2 stay first. When DF-1 plus the export is usable, the build report must say so explicitly (path, schema version, commit) so it can be relayed.
