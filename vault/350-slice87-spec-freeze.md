# 350 — Slice 87 spec freeze (Cycle 346, Slot 2, Odd Hardening Track): continuous track shear transport and implicit yaw damping

**SPEC FROZEN.** Base: `main` at 8e5be7f. Follows Notes 348 and 349; this note supersedes their draft choices where they differ. Build: cycle 347, slot 3. Research/specification only; no engine source or shared Cartograph library file was changed. Nothing was pushed and no full test suite was run.

## 1. Decision
The new default combines fixed chassis cells, monotonic MUSCL transport of normalized bristle shear, and implicit high-pass damping of each track's lateral yaw and the differential longitudinal slip of the two tracks. Default ζ_y = 0.5. The Slice 84–86 Lagrangian model remains available as legacy mode. No speed-dependent switch, no donor-cell default, no filtering of reported yaw.

This wake also found an additional problem: at 8 m/s counter-rotation and 60 Hz, the previous combined prototype left the ground because a saturated sprocket motor cannot hold the belt speed assumed by the implicit solve. Section 3.2 freezes a correction tested in the isolated prototype.

## 2. Frozen API

### 2.1 Cartograph widget
Add the following to `cg/universal_track_terramechanics_nim/src/track_terramechanics_lib.nim`, version **1.1.0**. All existing 1.0.0 signatures and behavior remain, including `initShoeRing`, `advanceBelt`, `shoeXFromFront`, `updateHighPass`. Do not change the fields of `ShoeRing`. Keep `plasticShearStep` in its current engine location.

```nim
type
  YawDamper*[T: SomeFloat] = object
    lateral*, longitudinal*: T       ## Low-passed modal slip rates [1/s]

  FixedCellScratch*[T: SomeFloat] = object
    x*: seq[T]                       ## n fixed cell centres along the track
    zx*, zy*: seq[T]                 ## n + 3 padded oriented transport arrays
    limit*, weight*, slipY*, basis*: seq[T]  ## length n each
    wheel*: seq[int32]               ## length n; nearest contacting wheel, -1 if none

func initFixedCellScratch*[T: SomeFloat](r: ShoeRing[T]): FixedCellScratch[T]
func bristleToNormalized*[T: SomeFloat](x, y, kShear: T): tuple[x, y: T]
func normalizedToBristle*[T: SomeFloat](x, y, kShear: T): tuple[x, y: T]
func mcSlope*[T: SomeFloat](a, b, c: T): T
proc advanceFixedCells*[T: SomeFloat](r: var ShoeRing[T]; vBelt, h: T; law: ShoeLaw[T];
    pressure: openArray[T]; scratch: var FixedCellScratch[T]): float64
    ## Returns elastic shear energy before transport minus energy after transport [J].
func modalYawDamping*[T: SomeFloat](zeta, stiffness, totalStiffness, inertia: T): T
func updateYawFilter*[T: SomeFloat](value: var T; rate, h, tauF: T)
func solveYawSystem*[T: SomeFloat](a: var array[3, array[4, T]]): array[3, T]
func addCompensatedTrackEnergy*[T: SomeFloat](sum: var T; correction: var float64;
    increment: float64)
```

- `initFixedCellScratch` is the only allocating function above. It precomputes `x_k = L/2 - (k + 1/2) * pitch`.
- Transport preconditions: validated finite inputs, `law.kShear > 0`, matching array lengths. Use assertions for length mismatches; do not resize during stepping.
- `modalYawDamping` returns `2 * zeta * stiffness * sqrt(inertia / totalStiffness)` when every input used as a divisor or square-root argument is positive; if zeta, stiffness, total stiffness or inertia is ≤ 0, return 0.
- `updateYawFilter` delegates to one scalar update equivalent to the existing `updateHighPass`: if tauF > 0, value += (rate − value) · min(1, h/tauF); otherwise value = rate.
- `solveYawSystem` is Gauss–Jordan elimination on the augmented matrix with partial pivoting. Choose the row with strictly larger absolute pivot; ties keep the lowest row index. Inactive modes are identity rows. The assembled active system is nonsingular; assert a finite nonzero pivot.
- No global scratch, no engine types and no new widget dependencies.

### 2.2 Engine types and procedures
In `src/nim_physics/dynamics/tracked.nim`:

```nim
type
  TrackSoilResponse* = enum
    tsrContinuousYaw = 0       ## New default
    tsrLegacyDiscrete = 1      ## Slice 84–86 behavior

  TrackedYawControl*[T: SomeFloat] = object
    soilResponseCode*: uint8   ## 0 continuous, 1 legacy
    yawDamperZeta*: T
    yawDampingConfigured*: bool
    hasAdvanced*: bool
    filters*: array[2, YawDamper[T]]
    ledgerCorrection*: array[11, float64]
    scratch*: array[2, FixedCellScratch[T]]
    groundBodies*: seq[BodyHandle]
    groundForce*: array[3, seq[Vec3[T]]]
    groundTorque*: array[3, seq[Vec3[T]]]

# Appended fields; do not insert into existing field lists:
# TrackedVehicle[T].yawControl*: TrackedYawControl[T]
# TrackState[T].yawDamperTorque*: T       (report only)
# TrackReport[T].yawDamperTorque*: T      (report only)
```

The configuration is stored once per vehicle because the longitudinal mode couples both tracks. TrackConfig is unchanged. Re-export the widget types and new widget functions through `src/nim_physics/dynamics/tracked.nim`, which is already re-exported by the public engine.

In `src/nim_physics/dynamics/world_tracked.nim` (included by world.nim):

```nim
proc setTrackedSoilResponse*[T: SomeFloat](w: var PhysicsWorld[T]; idx: int32;
    mode: TrackSoilResponse; yawDamperZeta: T = T(0.5))
func trackedSoilResponse*[T: SomeFloat](w: PhysicsWorld[T]; idx: int32): TrackSoilResponse
```

There are no world-level configuration flags. `makeCrawler` signatures and other constructors remain unchanged and create continuous vehicles.

### 2.3 Initialization and setter rules
1. Registration rejects a mode code other than 0 or 1, or a zeta that is nonfinite or negative, with ValueError before changing the world.
2. Continuous vehicle, unconfigured: zero zeta becomes 0.5; a positive zeta is kept. Configured continuous vehicle: keep zeta, including an intentional zero. Set `yawDampingConfigured` to true.
3. To register a directly constructed vehicle with yaw damping disabled, set `yawControl.yawDampingConfigured = true` and `yawControl.yawDamperZeta = 0`. After registration, call `setTrackedSoilResponse(w, idx, tsrContinuousYaw, T(0))`.
4. Legacy registration stores canonical legacy values: code 1, zeta 0.5, configured true, zero filters and corrections.
5. Registration discards any caller-supplied runtime filters, corrections and `hasAdvanced`, as it already rebuilds track states and the ledger. Allocate per-track scratch for **both** modes at registration and restore, so switching before the first step does not allocate. Allocate ground buffers with capacity equal to the total number of road wheels on both tracks.
6. Setter validation happens before mutation. It raises ValueError for an invalid index (< 0 or ≥ vehicle count), unknown mode, or nonfinite/negative zeta. The getter raises ValueError for an invalid index. This differs from older tracked setters that silently ignore invalid indices; leave those unchanged.
7. Changing transport mode is permitted in either direction only while `hasAdvanced` is false. Otherwise raise ValueError without changing anything. Set `hasAdvanced` true for every valid dynamic-chassis vehicle at the start of its first tracked substep, including a sleeping vehicle and both modes. A nonpositive substep does nothing. A vehicle added to an already-running world can therefore be configured before its own first step.
8. A mode change before the first step resets filters and corrections. Changing only zeta in continuous mode is allowed at any time and preserves filters, unless the new zeta is zero, in which case clear the filters. Switching to or setting legacy stores the canonical legacy values above; retain the existing physical state and ledger.
9. Wake the chassis island with `wakeIslandOf` only if the effective configuration changed. A no-op setter call does not wake it.
10. After registration, callers change these settings only through the setter. Shoe count is fixed at registration; custom counts are created by registering a TrackedVehicle with the desired TrackConfig.pitch.

### 2.4 Reports and compatibility
- `mzLateral` remains the shear-only lateral moment about the track contact centre, preserving Slice 85 reference comparisons.
- Add lateral yaw-damper forces to fy and mz; add longitudinal yaw-damper forces to fx, dampX and mz. Use the existing mz convention: lateral contribution `dot(point - pos, axisX) * fy`; longitudinal contribution `-dot(center - pos, axisY) * fx`.
- Reset `yawDamperTorque` to zero at the beginning of each awake track evaluation. Accumulate into it exactly the sum of the new damper contributions made to that track's mz (about the chassis centre). Copy it to TrackReport. It is zero in legacy mode and cleared when the track is airborne.
- Legacy mode preserves the original arithmetic and ordering of Slices 84–86. Non-tracked worlds remain bit-identical.
- Existing Slice 84–85 tests run with the new default. Retain a separate legacy regression for the baseline fixtures. Where an old test specifically checks discrete shoe replacement, pin that specific check to legacy and add the corresponding continuous-cell check; do not relax physical gates.

## 3. Frozen numerical method

### 3.1 Transport
- Continuous cell centres are `x_k = L/2 - (k + 1/2) * pitch`. Keep ring.phase = 0 and ring.transitions = 0, including while airborne. Do not call `advanceBelt` for a continuous vehicle.
- Slip accumulation still uses `plasticShearStep`, followed by the existing free-belt relaxation. Then transport using the updated belt speed, as today.
- If belt speed is exactly zero or h ≤ 0, leave shear and exit values unchanged.
- Orient cells from the leading edge: for positive belt speed q = k; for negative belt speed q = n − 1 − k. Reversal changes only this orientation.
- Convert j to z = j (1 − exp(−|j|/K)) / |j|, with zero mapping to zero.
- C = |belt| h / pitch. Shift by whole = int(floor(min(C, n))) cells in one linear pass, inserting zeros at the leading edge. If C ≥ n, clear all cells and do not apply a fractional step. Otherwise f = C − whole.
- If f > 0, compute each component's face `F_i = z_i + 0.5 * (1 - f) * s_i`, then `z'_q = z_q + f * (F_(q-1) - F_q)`. Inflow into q = 0 is zero. The upstream ghost before q = 0 is zero; the downstream ghost after q = n − 1 equals the last cell.
- Componentwise MC slope: zero if the left and right differences are zero or have opposite signs; otherwise the difference with the limiting magnitude, `s = sign(dl) * min(0.5 * abs(c - a), 2 * abs(dl), 2 * abs(dr))`, where `dl = b - a` and `dr = c - b`.
- Convert back: if |z| > 0, j = z / |z| · (−K ln(1 − min(|z|, limit))); limit is 0.99999 for f32 and 0.999999999 for f64. Zero stays zero.
- Book U_before − U_after into exitDissipation, including liftoff release through the same accumulating field. Use the normalized shear and current pressure to compute `U = sum_k area * 0.5 * tauLimit(law, p_k) * K * (zx_k^2 + zy_k^2)`.
- Exit report: for f > 0, convert the trailing face of the shifted last cell back to j and store it in exitX/exitY. For f = 0 and a nonzero whole shift, store the original cell at oriented index n − whole (the last whole cell to leave). This is report data only.

### 3.2 Implicit damping
Extract the existing sprocket drive block into a local template without changing its arithmetic. Legacy calls it inside the original per-track loop. Continuous mode evaluates contacts, pressure, shear and existing mean-slip damping for both tracks, then the new yaw damper, then both sprocket drives.

- Modes 0 and 1: lateral yaw of left and right tracks. Mode 2: differential longitudinal slip.
- Weight `w_k = area * tauLimit(soil, p_k) / K`. Compute tan(phi) once per track/substep.
- For each track, `W_s = sum w_k; xbar = sum(w_k x_k) / W_s; q_k = x_k - xbar; K_s = sum(w_k q_k^2); g_s = sum(w_k q_k u_y,k) / K_s`. Slip is relative to the ground under the nearest contacting wheel. Disable a mode if its weight is zero or stiffness ≤ 1e-9, matching the prototype.
- Longitudinal mode requires both tracks loaded. `y_s = side_s * abs(roadWheels[0].z); ybar = sum(W_s y_s) / sum W_s; a_s = -(y_s - ybar)`; `K_2 = sum(W_s a_s^2); g_2 = sum(W_s a_s meanU_x,s) / K_2`.
- Each unit modal force is weight times centred coordinate divided by modal stiffness. Lateral forces are applied per cell; longitudinal forces at each track centre.
- K_total is the sum of active stiffnesses. I is chassis inertia about the load-weighted ground normal. `C_m = modalYawDamping(zeta_y, K_m, K_total, I)`.
- Filter target and implicit equation: `(Id + h diag(C) A) lambda = -diag(C) (g - g_filtered)`. Save the initial augmented matrix for any re-solve.
- Chassis mobility: `A_ij = invMass * dot(F_i, F_j) + dot(T_i, invInertia * T_j)`. Include symmetry when assembling.
- **Dynamic ground:** for every dynamic ground body, aggregate the equal-and-opposite unit forces and torques of each mode, using the same application points and nearest wheels as the applied forces. Aggregate a shared body across both tracks. Add `invMass_g * dot(F_gi, F_gj) + dot(T_gi, invInertia_g * T_gj)`, with torques about that ground body's centre of mass. Static and kinematic ground add nothing. Skip this aggregation entirely if no contacting wheel is on a dynamic body.
- **Belts:** only mode 2, diagonal entry, adds `b_s^2 * sprocketRadius_s^2 / beltInertia_s`, where `b_s = W_s a_s / K_2`, times a factor.
  - Free belt: factor 1.
  - Driven belt: initially factor 0 (servo-held).
  - After the initial solve, for each driven belt compute the candidate fx = existing st.fx + λ₂ · W_s a_s / K₂, and the unclamped motor torque using the existing drive formula.
  - Compute the torque cap: maxTorque, further reduced by maxPower / powerSpeed when powerSpeed > 0; cap = 0 if maxPower ≤ 0. Use the existing powerSpeed expression with the candidate fx.
  - Factor = 1 if abs(unclamped motor torque) > cap; otherwise factor = brake. This follows the derivative of the existing drive: feed-forward cancels track force before the factor (1 − brake), and a saturated motor no longer compensates it.
  - If any factor increased, rebuild from the saved matrix with the new factors and solve again. Repeat at most three checks; factors only increase within a substep. If nothing changes on the first check, do not solve again.
  - A brake that locks a belt to zero is still handled by the existing drive; do not add a separate branch.
- No speed threshold and no clipping of damper forces.
- Apply lateral forces per cell and their equal-and-opposite reactions through `addTrackedReaction`. Apply longitudinal forces at track centres and reactions at the nearest contacting wheel to that centre. All new damper work on chassis, belts and ground goes through existing damperDissipation.
- After applying forces, update filters using the current modal rates. Use each track's damperTauF for lateral modes and the average of both for longitudinal mode.
- Clear the filter of an inactive mode. Thus losing contact on a track clears its lateral filter; losing contact on either track clears the longitudinal filter. Sleeping vehicles retain state as today.
- If ζ_y = 0, skip the new damping assembly and solve, and keep all three yaw filters zero. Continuous transport and compensated ledger remain active.

### 3.3 Compensated energy ledger
Use the same Kahan update measured in Note 349, in **both f32 and f64**, only for continuous vehicles (including ζ_y = 0). Legacy retains its original additions.

```nim
let y = increment - correction
let t = T(float64(sum) + y)
correction = (float64(t) - float64(sum)) - y
sum = t
```

Pass the original increment expression converted to float64. Fixed correction indices:
0 pressureWork, 1 exitDissipation, 2 contactWork, 3 motorWork, 4 brakeWork, 5 externalGravityWork, 6 suspensionWork, 7 damperDissipation, 8 compactionWork, 9 groundWork, 10 slipDissipation.

Replace every accumulation of these fields in world_tracked.nim, including setTrackedFirmGround, finishTrackedLedger, sleep/wake contact work and liftoff. Branch per vehicle on its mode. Do not compensate deltaKEChassis, deltaKEBelt or deltaUShear: they are differences from initial energies, not increments. Keep public TrackedLedger fields and the existing residual, energy-flow and relative-residual functions unchanged; gates use the stored public values.

Ledger gate at every observation:
`abs(residual) <= max(A, R * energyFlow)`.
Use absolute floor A = 1e-8 J and tolerance R = 1e-10 for f64; A = 1e-2 J and R = 1e-4 for f32. With one substep, observe every step(). With multiple substeps, observe every outer step(); additionally, the two-substep tests save and restore after a step and require identical continuation.

Accumulated damper dissipation and exit dissipation must each be ≥ −1e-6 of energy flow for f64 and ≥ −1e-4 for f32, allowing the same absolute floor.

## 4. Snapshots and hashes
Always write **TRKV v2** when the tracked system is active. Exclude the whole `yawControl` field and both report fields mzLateral and yawDamperTorque, plus existing plantedLateralScale, from generic base encoding, decoding and hashing. This leaves the base body byte-identical in layout to v1. Use names unique enough not to affect other objects that reuse tvPut/tvGet.

v2 layout, using the existing binary codec:
1. uint32 version = 2.
2. v1 base encoding of TrackedSystem.
3. uint32 vehicle count.
4. For each vehicle in system order:
   - uint8 soilResponseCode
   - uint8 flags: bit 0 = yawDampingConfigured, bit 1 = hasAdvanced; bits 2–7 must be zero
   - T yawDamperZeta
   - T filters[0].lateral
   - T filters[0].longitudinal
   - T filters[1].lateral
   - 11 × float64 ledgerCorrection, in the index order above

Set filters[1].longitudinal to zero on decode. Trailer size: 4 bytes plus 2 + 4·sizeof(T) + 88 bytes per vehicle.

Decode entirely into SnapshotStage. Version 1: restore every vehicle as canonical legacy and set hasAdvanced = true, so an old saved world cannot change transport mode. Version 2: require matching vehicle count and valid fields. Reject unknown versions as unsupported version; reject wrong counts, truncation, trailing bytes, unknown modes or flag bits, unconfigured vehicles, negative damping, nonfinite values, and noncanonical legacy configuration as inconsistent state. For continuous vehicles require fixed ring phase and zero transitions. Allocate scratch and ground buffers for every restored vehicle. Reset report-only fields. Assign to the stage only after validation; a failed load leaves the current world unchanged.

Hash: compute the existing generic hash over the base system. Then, only for continuous vehicles and in vehicle order, append tag uint64 0x53383759, uint64 vehicle index, and all persisted extension fields in trailer order. If there are no continuous vehicles, append nothing. Mixed legacy/continuous worlds therefore preserve each legacy vehicle's representation. Never hash scratch or report-only fields.

## 5. Performance requirements and measurements
Mandatory optimizations, matching the measured prototype:
1. Precompute fixed cell x coordinates at registration.
2. Precompute tan(phi) once, cache per-cell weights, slip and nearest wheels in per-vehicle SoA scratch, and reuse them across the damping passes.
3. Compute each lateral mode's resultant force and torque from two weighted scalar sums.
4. Skip dynamic-ground aggregation when no dynamic ground is present; compute symmetric mobility pairs once in production.
5. In transport, convert each cell from j to z once, combine that conversion with before-energy, and combine inverse conversion with after-energy. Compute each MUSCL face once and carry the previous face into the next cell.
6. Skip the unused leading-edge slip calculation and legacy exit counting in continuous mode.
7. Allocate all buffers at registration or restore. No per-step allocation, no global mutable scratch, no change to compiler flags or FMA policy. No persistent cross-substep shear cache is required.

Scratch experiment: /workspace/nim-physics-cycle346/ (bench2.nim, timing2.log, check2.log, diag*.log). Release builds with --mm:arc, one process, 11 t firm crawler, 20 shoes, 240 Hz, 1 s settle, then 10 s measured per run. After one warm-up run per mode, five repetitions alternated forward and reverse order. Median ms/step:

| precision | belt m/s | legacy | Note 349 prototype | optimized + saturation correction | original ratio | optimized ratio |
|---|---:|---:|---:|---:|---:|---:|
| f64 | 0.6 | 0.02611 | 0.03840 | 0.02919 | 1.471× | **1.118×** |
| f64 | 0.1 | 0.02579 | 0.03837 | 0.02894 | 1.488× | **1.122×** |
| f32 | 0.6 | 0.01944 | 0.02933 | 0.02220 | 1.510× | **1.142×** |

The optimized prototype includes compensated summation, but not the new dynamic-ground term's extra work (static ground). The production benchmark must measure the complete implementation again.

Accuracy checks, 46.1 s default-speed runs: f64 optimized mean yaw 0.06921591 rad/s and lateral moment −50072.399 N m, matching the original combined prototype; f32 optimized mean yaw 0.06921597 rad/s, lateral moment −50072.178 N m, final ledger 3.753e-8 and maximum observed ledger 2.383e-7. Reverse f64 at 60 Hz: mean yaw −0.06922626 rad/s and lateral moment 50049.790 N m, also matching the original.

High-speed diagnostic: 11 t firm crawler on a large static plane, counter-rotation at 8 m/s, 60 Hz. Legacy remained on the ground (yaw 5.572 rad/s after up to 3 s). The previous combined prototype left the ground within the first second. With belt mobility added for saturated drives, both forward and reverse 8 m/s pivots remained on the ground at 60, 120 and 240 Hz; at 60 Hz the final yaw after 3 s was ±4.413 rad/s (legacy rotated faster). In a separate 6 s, 60 Hz run the corrected model had CV 0.08236, so ±8 m/s cases are robustness cases rather than strict steady-turning cases.

## 6. Files and Cartograph integration
Today `src/nim_physics/dynamics/tracked.nim` is the only engine importer; it imports `cg/universal_track_terramechanics_nim/src/track_terramechanics_lib as trackLib` and re-exports selected symbols. The installed 1.0.0 source is byte-identical to .cartograph/library/universal/universal-track-terramechanics-nim. This wake scanned .cartograph/library and .cartograph/departments again; universal-track-terramechanics-nim remains the direct fit, universal-vof-transport3d-nim is coupled to a 3-D grid, and universal-vehicle-tire3d-nim continues to supply soils.

Build-wake integration:
1. Copy the current registry widget into a staging directory outside the repository and shared library.
2. Add kernels, widget tests and example usage there.
3. Run `cartograph validate <staging-dir>`. Only if green, run `cartograph checkin <staging-dir> --bump minor --no-publish --reason "Add fixed-cell MUSCL transport and implicit yaw-damping kernels"`. Verify the resulting version is 1.1.0.
4. Run `cartograph upgrade cg/universal_track_terramechanics_nim --version 1.1.0`. Verify installed and registry versions and sources match.
5. Keep the same import path in src/nim_physics/dynamics/tracked.nim and add the new symbols to its exports. src/nim_physics/dynamics/world_tracked_yaw.nim uses those re-exported symbols. Do not copy widget code into src/. No cloud publication, production deployment or merge.

| file | change |
|---|---|
| cg/universal_track_terramechanics_nim/ (src, tests/test_track_terramechanics.nim, examples/example_usage.nim, widget.json, track_terramechanics.nimble, validation stamp) | Install 1.1.0 through Cartograph; widget tests and example |
| src/nim_physics/dynamics/tracked.nim | Types, fields, exports, hashing |
| src/nim_physics/dynamics/world_tracked.nim | Registration, setter, validation, transport and ledger branches, drive ordering |
| src/nim_physics/dynamics/world_tracked_yaw.nim (new) | Yaw-damping solver and dynamic-ground aggregation; included by world_tracked.nim immediately after addTrackedReaction |
| src/nim_physics/dynamics/world.nim | No change required; world_tracked.nim includes the new solver file |
| src/nim_physics/dynamics/snapshot_tracked.nim | TRKV v2 and v1 migration; verify hydraulic snapshots that reuse its generic codec |
| tests/fixtures/slice87_trkv_v1_f32.bin, _f64.bin | Keep existing baseline fixtures unchanged |
| tests/slice87_common.nim (new) | Shared continuous-test helpers and explicit sweep table |
| tests/test_slice87_kernels.nim, tests/test_slice87_lowspeed_yaw.nim, tests/test_slice87_sweep.nim, tests/test_slice87_determinism.nim, tests/test_slice87_scene.nim (new) | Tests in section 7 |
| tests/test_slice85_sweep.nim | S87-1 with strict gates at every speed, split into separate tests |
| tests/test_slice84_tracked.nim, tests/test_slice85_turning.nim, tests/slice85_common.nim | Existing regressions on new default; S85-4 gap adjustment; reference comparisons |
| tests/shards.json and existing time-budget metadata if required by runner | Record shards |
| tests/test_slice39_packaging_and_dedup.nim | Keep existing widget entry; check for duplicate implementations |
| benchmarks/bench_slice87_yaw.nim (new), benchmarks/bench_suite.nim, benchmarks/alloc_manifest.tsv, benchmarks/bench_alloc_gate.nim | Benchmarks and allocation audit |
| examples/crawler_precision_positioning.nim (new), existing examples/excavator_cycle.nim and examples/dozer_worksite.nim | Full viability scene; regression smoke for existing examples |
| README.md, nim_physics.nimble (only if a benchmark task is registered), vault build note, INDEX.md, OPEN_QUESTIONS.md, ARCHITECTURE.md | Document default change, legacy API and results |

## 7. Frozen tests
Every kernel and dynamic test runs in **f32 and f64**, with identical cases. Dynamic tests use real PhysicsWorld.step(); determinism tests also use stepParallel(). Defaults unless stated: 11 t, L = 2.67 m, gauge = 2.2 m, width = 0.38 m, firm μ = 0.8, K = 0.025 m, 20 shoes, 240 Hz, one substep, sleeping disabled, ζ_y = 0.5. Settle 1 s before driving. Use raw yaw, not filtered yaw.

Metrics:
- Population standard deviation; CV = SD / abs(mean). If abs(mean yaw) < 0.005 rad/s, require SD ≤ 0.001 rad/s instead of CV ≤ 0.02, except in S87-1 and the viability turning windows, where mean yaw must itself remain nonzero and CV must pass.
- Closure = abs(Σ mean track mz + mean compaction yaw) / abs(mean couple), with couple = Σ_s −y_s fx_s as in tests/slice85_common.nim. If abs(mean couple) < 1 N m, divide by Σ abs(mean track mz); if that is also < 1 N m, require the numerator ≤ 1e-3 N m. In S87-1 keep the original denominator and require a nonzero couple.
- Steady duration after settling: max(20, 1.5 L / slowest moving belt + 6) s. Measure the last 5 s.
- Geometries (mass kg, L, gauge, width): G2 = (2000, 1.5, 1.2, 0.25), G11 = (11000, 2.67, 2.2, 0.38), G30 = (30000, 3.6, 2.4, 0.6), G40 = (40000, 4.0, 2.8, 0.7).
- Flat sweep and high-speed tests use a static box with half extents (1000, 1, 1000) m centred at (0, −1, 0), so vehicles do not leave the support.

### S87-0 kernels and API — tests/test_slice87_kernels.nim and widget tests
1. Registration defaults; direct unconfigured positive zeta; direct configured zero; setter zero; legacy registration; vehicle added after the world has started.
2. Invalid setter and registration inputs: index −1 and vehicle count; cast unknown enum values 2 and 255; zeta NaN, +Inf, −Inf, −0.1. Assert ValueError and unchanged world hash. Allow mode switching before first step; reject it after first step, including when the first step was sleeping. Changing zeta later preserves filters.
3. Zero belt and zero h leave ring unchanged. Test n = 1, 2, 5, 20, 21, 80 and Courant numbers 0.3, 1, 1.7, n, n + 0.5.
4. Forward/mirrored backward transport agree to 1e-12 f64 and 1e-6 f32 in normalized shear.
5. Against an independent test implementation of section 3.1: normalized shear error ≤ 1e-12 f64 and ≤ 2e-6 f32.
6. Conservation: sum of input z = sum of output z + sum of outgoing trailing-edge z, within 1e-11 f64 / 1e-5 f32. Include whole-cell outflow. Normalized magnitude ≤ the precision limit; monotone input creates no overshoot beyond the input range plus zero, within the same tolerance.
7. Modal coefficient, filter steady convergence at constant input, compensated sum (add 1 followed by many increments too small to change the f32 sum), and 3×3 solver with a needed row pivot.
8. Existing widget tests for advanceBelt remain unchanged.

### S87-1 restored low-speed gates — tests/test_slice85_sweep.nim
Run all 54 existing cases per precision: G2, G11, G40 × belt {0.1, 0.6, 2.0} × μ {0.3, 0.8} × steering {−1, −0.5, 0}. Every case: finite, CV ≤ 0.02, closure ≤ 1e-3 and the section 3.3 ledger gate. Delete `LowSpeedCvCeiling` and the known-unmet branch. Preserve all turning-resistance trend checks. Do not duplicate these 108 runs in a new file.
Split into one test per precision, geometry and speed, covering both frictions (18 tests total). Keep the three steering ratios together to check trends.

### S87-2 independent accuracy — tests/test_slice87_lowspeed_yaw.nim
- Pivot at 0.1 m/s: G11 firm 0.8; G30 firm 0.8; G30 sandy loam including cohesion; G2 firm 0.3; G40 firm 0.8; G11 firm 0.8 with K = 0.1. One-track turn at 0 and 0.1 m/s for G11 and G30 loam.
- Independent reference must converge. Mean yaw relative error ≤ 1 % against bristle reference for firm pivots; ≤ 2 % for loam and one-track turns. Lateral moment relative error ≤ 1 % against bristle reference. Ratio absolute error ≤ 3e-3 for firm pivots with μ > 0.
- For firm pivots with K/L ≤ 0.01, Wong–Chiang ratio relative error ≤ 2 %. Each sprocket torque within 1 % of the bristle reference for firm pivots.
- Preserve existing S85-2/3/5 gates. S85-4: keep bristle agreement; pin the documented 5–10 % Wong–Chiang gap to legacy and report the new gap without requiring its old size.
- Straight drawbar on firm ground: 20 kN opposing force at ground height, belts 0.1 and 1.0 m/s, new and legacy worlds. Average loads, slip and forces over the last 5 s. Mean total traction within 1 % of Janosi–Hanamoto evaluated at the mean load and mean slip, and within 0.5 % of legacy mean traction.

### S87-3 disturbance rejection
Run two identical default crawlers to steady pivot for 46.1 s. Add external yaw torque 0.02 · I_yaw / 0.1 s to one for 0.1 s. In the interval 3–5 s after the pulse, CV ≤ 0.02. RMS difference of yaw rates between perturbed and unperturbed runs over 3–5 s must be < the RMS over the first 2 s and < 0.001 rad/s.

### S87-4 transitions and holding
- Reverse default pivot from +0.1 to −0.1 m/s abruptly. Cells remain fixed; the final 5 s of the subsequent full steady run have the opposite yaw sign, CV ≤ 0.02 and closure ≤ 1e-3.
- On a 5° slope, drive uphill at 0.1 m/s for 2 s, brake fully for 3 s, then hold 10 s. Repeat with sleeping enabled and disabled. Maximum drift during hold ≤ 5 mm and ≤ legacy drift + 1 mm. With sleeping enabled, verify sleep, change controls to drive, and verify wake.
- Lift both tracks by applying an upward external force of 3 × vehicle weight for 0.4 s, then release it and run until 3 s after release. Verify that while both tracks are airborne they have zero shear, zero yaw filters and zero yawDamperTorque, cells remain fixed with moving belts, and released energy is booked. Check the ledger throughout lifting and landing.
- Partial contact: place a static platform under the left track only, with its edge at the crawler's centre plane, and a lower static floor 2 m below the right track. After 1 s, verify the airborne right track has zero lateral filter and shear, the left track remains loaded, and the longitudinal filter is zero.
- Towing: run with both belts free for 5 s after a 2 s drive; finite state and ledger closure.

### S87-5 moving ground
- G11 on a 20 × 20 m kinematic platform translating along +x at 0.2 m/s and rotating about +y at 0.01 rad/s, initialized with the crawler velocity and angular velocity of the platform. Repeat on a 100,000 kg dynamic platform under gravity.
- Measure platform-relative yaw and velocity. Across the final 5 s of a 46.1 s pivot: CV ≤ 0.02, closure ≤ 1e-3. Kinematic platform: mean relative yaw within 2 % of the bristle reference.
- Lighter dynamic platform: 5,000 kg, 60 Hz, 10 s; crawler remains supported and ledger closes.
- Two different ground bodies: left and right tracks on separate parallel dynamic platforms of 100,000 kg each; verify finite motion and equal total reactions through momentum.
- Gravity-free isolation: extend the setup of tests/test_slice84_tracked.nim with a 30,000 kg dynamic platform and equal opposing 20 kN pressing forces; slow counter-rotation ±0.1 m/s for 10 s. Total linear and angular momentum about the world origin: maximum change divided by max(1, maximum crawler linear/angular momentum magnitude respectively) ≤ 1e-5 f64 and ≤ 1e-3 f32.

### S87-6 energy and allocations
Check section 3.3 after every step in the default pivot, reversal, 60 Hz stiff K = 0.005 pivot, and loam pivot, both precisions. Change firm ground with setTrackedFirmGround midway and verify the ledger includes that change.
Allocation audit: compile with -d:nimAllocStats --mm:arc; after 1 s settling and 2 s driving, count allocations inside 1,000 steps, including a reversal and a brief full brake. Require zero allocations for serial stepping. The existing non-tracked allocation benchmark must remain zero.
Negative controls: plantedLeak must fail the ledger gate in the default pivot, or the momentum gate on dynamic ground; plantedLateralScale = 0.05 must fail the S87-2 bristle lateral-moment or ratio gate.

### S87-7 determinism and snapshots — tests/test_slice87_determinism.nim
- Two crawlers separated by 20 m, plus a third crawler on a dynamic platform. Run 12 s at 120 Hz: settle, slow pivot, reverse at 5 s, lift and land the second crawler around 8 s.
- Record worldStateHash after every step. Serial, serial rerun, and stepParallel with 1, 4 and 8 workers must have bit-identical streams, separately for each precision.
- Save and restore during continuous transport, immediately after reversal, while airborne, and during sleep. Each restored run continues bit-identically to the end. Re-saving a restored v2 world produces identical TRKV bytes.
- Mixed world: one continuous and one legacy vehicle; round-trip and continue identically.
- Load committed v1 fixtures from Note 349 and require saved and +1 s hashes:
  - f64: 6970782868923073665 → 10456215240930022711
  - f32: 14617491075248615435 → 7390893468640345350
  Verify fixture SHA-256 values recorded in Note 349. Recreate the same scenario in a new legacy world and match both hashes. Resave loaded v1 as v2 and continue identically.
- Corruption: unknown version 0 and 3, truncated trailer, trailing byte, wrong vehicle count, mode 2, invalid flag bits, negative/NaN/Inf zeta, nonfinite filter and correction. Load into an existing world and require an error and unchanged world hash and saved bytes.
- Non-tracked world: run a small rigid-body scene and round-trip its snapshot; no TRKV chunk is written. Add a baseline hash captured from 8e5be7f before engine edits at the first build checkpoint.

### S87-8 legacy negative control
Default 11 t firm pivot in legacy mode at 0.1 m/s must have CV > 0.02 and match the default-length behavior of the baseline (record CV; Note 349 measured 0.08918). The same world in default mode must pass CV ≤ 0.02.

### S87-9 performance and packaging
benchmarks/bench_slice87_yaw.nim compares legacy and default modes in the same process using the section 5 protocol. Require median default/legacy ≤ 1.25 for **each** of f64 0.6 m/s, f64 0.1 m/s and f32 0.6 m/s. Timing is a standalone benchmark, not a wall-clock assertion in the parallel unit suite.
Run nimble verify_pkg in all its modes and a local clean nimble install; both must pass.

### Adversarial sweep — tests/test_slice87_sweep.nim
The following 48 cases are frozen explicitly; copy them into tests/slice87_common.nim. They were generated with local LCG seed 34587 and every listed value occurs at least twice. F denotes firm ground followed by μ; loam denotes sandy loam. Left belt = steer × right belt. Every fourth case, zero-based index % 4 == 3, reverses both commands halfway through.
| # | geometry | right belt m/s | terrain | steer | shoes | Hz | K m | ζ_y | reverse |
|---:|---|---:|---|---:|---:|---:|---:|---:|---|
| 0 | G11 | -2 | F1.2 | -0.5 | 20 | 120 | 0.005 | 0.5 | no |
| 1 | G40 | 0.01 | F0 | 0.5 | 21 | 120 | 0.025 | 0.5 | no |
| 2 | G11 | -0.05 | F0.15 | 0 | 20 | 120 | 0.005 | 0.5 | no |
| 3 | G30 | -0.5 | F0.3 | -0.5 | 2 | 120 | 0.005 | 0.5 | yes |
| 4 | G40 | -2 | F0.3 | 0.5 | 5 | 240 | 0.025 | 0.5 | no |
| 5 | G30 | 2 | F0 | -0.5 | 1 | 480 | 0.025 | 0 | no |
| 6 | G40 | 8 | F0.15 | 0 | 20 | 480 | 0.025 | 0 | no |
| 7 | G2 | 8 | F1.2 | -1 | 21 | 240 | 0.005 | 0.5 | yes |
| 8 | G30 | 0 | F0.15 | 0.5 | 20 | 480 | 0.025 | 0.5 | no |
| 9 | G11 | 0.1 | F0.8 | -1 | 20 | 240 | 0.005 | 0.5 | no |
| 10 | G40 | 0.5 | F0.3 | 0.5 | 1 | 60 | 0.1 | 1 | no |
| 11 | G30 | 0.01 | loam | 0 | 20 | 240 | 0.005 | 0.5 | yes |
| 12 | G40 | 0.05 | loam | -1 | 2 | 480 | 0.1 | 1 | no |
| 13 | G30 | -8 | F0.15 | -0.5 | 21 | 60 | 0.1 | 0.5 | no |
| 14 | G2 | 0.05 | F0.3 | 0.5 | 20 | 120 | 0.005 | 0.5 | no |
| 15 | G2 | 0.1 | loam | 0.5 | 21 | 480 | 0.025 | 1 | yes |
| 16 | G2 | 0.3 | F0 | -0.5 | 20 | 240 | 0.025 | 1 | no |
| 17 | G40 | -0.01 | F0.8 | -0.5 | 20 | 120 | 0.005 | 0.5 | no |
| 18 | G40 | -0.3 | loam | -0.5 | 20 | 480 | 0.025 | 0.5 | no |
| 19 | G40 | 2 | F1.2 | 0 | 20 | 120 | 0.005 | 1 | yes |
| 20 | G30 | 0.3 | F0.15 | 0 | 21 | 120 | 0.005 | 0.5 | no |
| 21 | G11 | 0.01 | F0.3 | -1 | 80 | 60 | 0.1 | 0 | no |
| 22 | G11 | 0 | loam | -0.5 | 21 | 240 | 0.025 | 0 | no |
| 23 | G11 | 8 | F0.8 | 0.5 | 80 | 120 | 0.1 | 1 | yes |
| 24 | G2 | -0.01 | F1.2 | 0.5 | 20 | 240 | 0.1 | 0.5 | no |
| 25 | G40 | -0.5 | F0.15 | -1 | 20 | 60 | 0.1 | 1 | no |
| 26 | G40 | 0.3 | loam | 0.5 | 80 | 60 | 0.1 | 0.5 | no |
| 27 | G40 | 0 | F0.3 | 0 | 80 | 60 | 0.1 | 0.5 | yes |
| 28 | G30 | 0.5 | F0.8 | -0.5 | 80 | 480 | 0.005 | 0.5 | no |
| 29 | G11 | -0.1 | F0.15 | -0.5 | 20 | 120 | 0.1 | 0.5 | no |
| 30 | G2 | -2 | F0 | -1 | 80 | 60 | 0.1 | 0.5 | no |
| 31 | G11 | 0.05 | F0.8 | 0 | 1 | 240 | 0.025 | 0.5 | yes |
| 32 | G2 | 0.01 | F0.8 | -0.5 | 5 | 480 | 0.005 | 1 | no |
| 33 | G2 | -8 | F1.2 | 0 | 20 | 480 | 0.025 | 1 | no |
| 34 | G2 | 0 | F1.2 | -1 | 1 | 120 | 0.005 | 1 | no |
| 35 | G2 | -0.5 | F1.2 | 0 | 80 | 240 | 0.025 | 0 | yes |
| 36 | G30 | -0.1 | F0 | -1 | 80 | 60 | 0.005 | 0.5 | no |
| 37 | G30 | -0.01 | F0 | -1 | 80 | 60 | 0.025 | 0 | no |
| 38 | G30 | -0.05 | F0.3 | -0.5 | 21 | 480 | 0.1 | 0.5 | no |
| 39 | G2 | 2 | F0.15 | 0.5 | 80 | 240 | 0.1 | 0.5 | yes |
| 40 | G30 | -0.3 | F1.2 | -1 | 21 | 60 | 0.005 | 1 | no |
| 41 | G2 | -0.05 | F0.8 | 0.5 | 2 | 60 | 0.025 | 0 | no |
| 42 | G30 | 0.1 | F0 | 0 | 5 | 60 | 0.1 | 0.5 | no |
| 43 | G11 | -0.01 | F0.3 | 0 | 21 | 480 | 0.1 | 0.5 | yes |
| 44 | G40 | -0.1 | F0.8 | 0.5 | 21 | 480 | 0.025 | 1 | no |
| 45 | G11 | -0.3 | F0 | 0 | 2 | 240 | 0.1 | 0.5 | no |
| 46 | G11 | 0.5 | loam | -1 | 20 | 240 | 0.025 | 0.5 | no |
| 47 | G11 | -8 | loam | -1 | 5 | 120 | 0.005 | 0 | yes |

For loam, set both soil.kShear and soilParams.kShear to the listed K before the first step, before any shear exists. Custom shoe counts are registered through addTrackedVehicle with the same chassis definition as makeCrawler.

Add five named cases, all with ζ_y = 0.5 and counter-rotating belts:
1. G11, F0.8, 0.1 m/s, 20 shoes, 240 Hz, K = 0.025.
2. Same as 1 at 60 Hz.
3. Same as 2 with K = 0.005.
4. G30, loam, 0.1 m/s, 20 shoes, 240 Hz, K = 0.025.
5. G11, F0.8, 8 m/s, 80 shoes, 60 Hz, K = 0.025.

Repeat named cases 1–4 with two substeps, keeping the outer timestep (so the substep is half as long). Total per precision: 48 + 5 + 4 = 57.

Classification and duration:
- **Strict:** abs(right belt) ≥ 0.05 and abs(right belt) < 8, the slowest moving belt ≥ 0.05 m/s, shoes ≥ 20, terrain ≠ F0, and ζ_y > 0. Includes 60 Hz. Run the steady duration; for reversal cases run twice that duration and reverse at the midpoint. Require CV ≤ 0.02 (or the near-zero alternative) and closure ≤ 1e-3 in the final 5 s.
- **Robustness:** all other cases, including ±8 m/s, stopped, ±0.01, fewer than 20 shoes, F0 and ζ_y = 0. Run 10 s for |belt| ≤ 2 and 5 s for |belt| = 8, reversing at the midpoint when designated.
- Every case, at every observed step: finite chassis, belt, shear, filter and ledger values; abs(z) ≤ the precision limit plus 1e-7; ledger closed; damper and exit dissipation satisfy section 3.3. Continuous cells remain fixed.
- Every case must remain within 3 m vertically of its initial ride height; with positive friction on the large plane this detects loss of support. Zero-friction cases may slide horizontally but must satisfy the same vertical bound.
- Zero allocations during measured stepping after the first 1 s of driving, in the allocation-instrumented run. Record peak per-track tangential force sqrt(fx² + fy²), peak lateral load imbalance and worst ledger; these force peaks are diagnostic.
- Split into separate tests of at most 8 cases per precision.

### Sharding and execution
Use separate unittest entries per precision and case group so tools/run_tests.nim can shard them through tests/shards.json. Target ≤ 30 worker-seconds per shard; split any shard exceeding 60 worker-seconds. Preserve every case when splitting. Keep existing S85-6 coverage without duplication. Run targeted tests during development. Any full nimble test must run through `/workspace/nim-physics-publish/publish.sh run-locked -- nimble test`, with the existing budget in warn mode (OQ-S85-3).

## 8. Proof-of-viability scene
`examples/crawler_precision_positioning.nim`: **190 s at 240 Hz = 45,600 steps**, one substep. Coordinates: +Y up, +X forward, left = −Z. Gravity −9.81 m/s²; sleeping disabled for this scene (sleep is covered by S87-4).

Geometry:
- Crawler A: 30 t excavator undercarriage, L 3.6 m, gauge 2.4 m, width 0.6 m, at (0, crawlerRideHeight, 0), heading 0, on a flat sandy-loam heightfield. Heightfield: 1 m spacing, x = −30…30 m, z = −30…28 m, all heights 0. The marked trench/target is the line z = 6 m parallel to +X; final alignment target relative to the initial heading is 0° after the two opposing pivots. The marker is diagnostic and does not alter terrain or controls.
- Crawler B: 11 t carrier, L 2.67 m, gauge 2.2 m, width 0.38 m, at (0, crawlerRideHeight, 40), heading 0. Its kinematic platform is a box with half extents (10, 1, 10) m, centre initially (0, −1, 40), top at y = 0, translating at (0, 0, 0.03) m/s from t = 0. B uses firm μ = 0.8, K = 0.025 m and starts with the platform's linear velocity. B mirrors A's commands.
- Both crawlers use default continuous mode and 20 shoes per track. Legacy comparison runs select legacy for both before the first step.

| time s (half-open) | command |
|---|---|
| 0–3 | settle; speed 0, brake 0 |
| 3–49 | left −0.1, right +0.1 m/s |
| 49–52 | full brake, both speeds 0 |
| 52–98 | left +0.1, right −0.1 m/s |
| 98–101 | full brake, both speeds 0 |
| 101–121 | both +0.1 m/s, creeping into the boxes |
| 121–167 | left 0, right +0.1 m/s |
| 167–177 | both −0.6 m/s |
| 177–190 | full brake, both speeds 0 |

Apply commands when the integer step index reaches round(time × 240).
- At 80 s save the complete world snapshot and restore it into a second world; map body handles from the original handles stored in that snapshot state.
- At 101 s, outside stepping, create one 200 kg box per crawler, dimensions 0.6 × 0.6 × 0.6 m. Box centre = crawler projected onto x/z + horizontal forward × (L/2 + 0.15 + 0.6 + 0.3), y = 0.31 m. Rotate the box to the crawler's yaw. Set box friction to 0.8 and initial velocity to the supporting ground velocity. The platform friction is also 0.8.
- At 121 s record each box's displacement relative to its supporting ground and destroy both boxes outside stepping.
- Exclude box creation, removal, snapshots and reporting from stepping allocation counts.

Runs: for each precision, full serial step(), full serial rerun, full 4-worker stepParallel(), full 8-worker stepParallel(), and the restored continuation from 80 s through 190 s. Also run one full serial legacy scene per precision for timing and baseline comparison. Record hashes every 240 steps and after each external scene edit, and require every hash stream for the same precision to be bit-identical.

Pass thresholds, for both crawlers and both precisions:
1. Zero nonfinite values.
2. Every step: ledger gate of section 3.3; cumulative damper and exit dissipation satisfy the same section.
3. Zero allocations inside stepping after t = 1 s, measured in a separate or additional allocation-instrumented serial run; do not use instrumented timings for performance.
4. Windows 39–49 s, 88–98 s and 157–167 s: ground-relative yaw CV ≤ 0.02 and closure ≤ 1e-3. The first window must have positive yaw, the second negative yaw.
5. In those windows, reference must converge; mean yaw and mean lateral moment each within **2 % relative** of the independent bristle reference, including sandy-loam cohesion. For B, mean lateral moment also within **2 %** of Wong–Chiang in all three windows. Use absolute lateral-moment magnitudes or signed relative errors with the reference magnitude as denominator.
6. At 98 s, each crawler's wrapped heading relative to its initial ground-relative heading is within 5° of zero.
7. From 101 to 121 s, unintended heading change ≤ 1°. Each box moves ≥ 0.20 m relative to its ground along the crawler's initial creep direction. Maximum box penetration into the ground or crawler ≤ 1 cm, sampled every step while boxes exist. Ground penetration: lowest box corner below y = 0. Crawler penetration: compute the minimum overlap of the box and chassis oriented boxes over the 15 separating-axis candidates (3 + 3 face normals and 9 cross products); return zero if any axis separates them; record both measures.
8. Every step, both tracks of both crawlers remain supported after the first settling second. All crawler chassis corners projected onto the horizontal plane remain at least 0.5 m inside their supporting surface. A and B never touch each other.
9. Every sample in 185–190 s: horizontal speed relative to ground ≤ 0.01 m/s and abs(relative yaw rate) ≤ 0.005 rad/s.
10. f32 versus f64: mean yaw in each window agrees within 1 % relative to f64; final wrapped headings differ by ≤ 2°.
11. Serial performance: median per-step time of the default scene ≤ 1.25× the legacy scene, for each precision. Time only the stepping calls.

Record to build/slice87_viability/: per-run JSON containing precision, mode, workers, step count, window means, CV, SD, lateral moments, reference values and relative errors, closure, headings at 3/49/98/101/121/167/190 s, box displacement and penetration, final speed and yaw, maximum absolute and relative ledger residual, final ledger components, minimum clearance to support edges, allocation count, median and p95 step time, legacy timing ratio, and final hash; write a compact hash-stream file for comparison. Exit nonzero on any failure.

Command line: default runs the complete matrix above. Options --precision=f32|f64|both and --smoke exist only for diagnostics and regression. **Smoke test:** tests/test_slice87_scene.nim runs a 12 s compressed schedule, serial and 4 workers, in both precisions: 0–1 settle, 1–3 pivot, 3–4 brake, 4–6 reverse pivot, 6–7 brake, 7–10 creep with boxes inserted at 7 s, 10–12 brake; save/restore at 8 s. Check finite state, ledger, allocations, box creation/removal and bit-identical hashes. The compressed test does not replace the full 190 s proof. Do not declare Slice 87 viable until the full scene passes.

## 9. Benchmarks and examples
- Add benchmarks/bench_slice87_yaw.nim as specified in S87-9, using universal-bench-stats-nim. Compile with `nim c -d:release --mm:arc --threads:on --path:src --path:. benchmarks/bench_slice87_yaw.nim`.
- Keep the existing tracked_vehicle benchmark scene; it now measures the new default. Add tracked_vehicle_legacy with the identical scene pinned to legacy, and tracked_vehicle_lowspeed with four crawlers counter-rotating at 0.1 m/s on firm ground. Register names wherever the benchmark suite lists scenes.
- Add corresponding rows to benchmarks/alloc_manifest.tsv and entries to benchmarks/bench_alloc_gate.nim, requiring zero steady allocations.
- Existing examples excavator_cycle.nim and dozer_worksite.nim use the new default. Run their existing short regression tests and a 10 s smoke run of dozer_worksite; retain their physical gates.
- Document in README.md the new default and the call `w.setTrackedSoilResponse(idx, tsrLegacyDiscrete)` for legacy behavior, plus compatibility of old snapshots.

## 10. Build order and local WIP commits
Commit each checkpoint locally on main with prefix `Cycle 347 (Slot 3): WIP Slice 87 —`. If interrupted, resume from the last checkpoint. Do not push from the build wake unless separately requested.
1. **Baseline:** verify clean tree and fixtures; capture and record non-tracked baseline hash and production legacy timing. Commit the baseline test data if any file is added.
2. **Widget:** stage, implement and test 1.1.0; validate, check in locally with --no-publish, upgrade cg/. Add tests/test_slice87_kernels.nim. Commit.
3. **API and persistence:** add engine types, registration, setter, scratch allocation, TRKV v2, v1 migration and hashing. Verify legacy fixture hashes before proceeding. Commit.
4. **Transport and ledger:** implement fixed-cell transport, airborne behavior and compensated accumulation at every site. Keep damping temporarily absent only within this WIP checkpoint. Commit.
5. **Damping:** implement both damping modes, drive ordering, dynamic-ground mobility, saturated-drive mobility and reports. Run default and 8 m/s/60 Hz probes and the performance benchmark. Commit.
6. **Tests:** update S85-6 and S85-4, add S87-1…8 and the sweep, shard long tests. Commit after targeted tests pass.
7. **Scene and benchmarks:** add the 190 s example, smoke test, benchmark/allocation entries and README documentation. Run the full viability scene and record results. Commit.
8. **Final verification:** run the full suite through `/workspace/nim-physics-publish/publish.sh run-locked -- nimble test`; fix failures and rerun failed targeted tests, then rerun the full suite if fixes affect shared behavior. Run nimble verify_pkg and nimble install. Update shards/time metadata as required, tidy the tree, write the build note and update vault indexes. Mark OQ-S85-4 resolved only if all gates pass. Final commit: build Slice 87 landed.

No gate may be relaxed silently. If a frozen gate fails, fix the implementation; a change to the specification requires a new vault note explaining the measured failure.

## 11. Sources
Local sources inspected this wake: Notes 348 and 349; src/nim_physics/dynamics/tracked.nim, world_tracked.nim and snapshot_tracked.nim; the installed and registry copies of universal-track-terramechanics-nim; tests/slice85_common.nim, test_slice84_tracked.nim, test_slice85_sweep.nim and test_slice85_turning.nim; examples/excavator_cycle.nim; benchmarks/bench_suite.nim. No external web pages were fetched for this freeze. The external references in Notes 348 and 349 remain background for the chosen method.
