# 349 — Slice 87 research (Cycle 345, Slot 1, Odd Hardening Track): continuous shear transport with implicit yaw damping

Date: 2027-01-01 (ET). Base: `main` at 335d957. Follows Note 348. Research only; no engine source changed. Nothing was pushed and no full test suite was run.

## 1. Recommendation
Use **A + B**: fixed chassis cells carrying normalized bristle shear, transported with monotonic MUSCL reconstruction, plus **two kinds of implicit high-pass damping** (lateral yaw on each track and differential longitudinal slip between tracks), default ζ_y = 0.5. Retain the Slice 84–86 Lagrangian model as a legacy mode.

This changes Note 348's preference. Damping alone at ζ_y = 0.5 did not reach CV ≤ 0.02. Continuous transport alone removed the ripple in most cases but still oscillated at 60 Hz with stiff shear (K = 0.005 m). The combination passed both default and stiff cases.

## 2. Measurements through the real `step()`
Scratch prototype and logs: `/workspace/nim-physics-cycle345/` (`iso/probe.nim`, isolated `iso/src`, `first.log`, `a.log`–`d.log`, `combined.log`, `comp.log`, `transitions.log`, `timing.log`). Unless stated: 11 t crawler, L = 2.67 m, gauge 2.2 m, width 0.38 m, firm μ = 0.8, K = 0.025 m, counter-rotating belts at 0.1 m/s, f64, 240 Hz, one substep, 20 shoes. Settle 1 s, then run max(20, 1.5 L/|belt| + 6) s; statistics use the last 5 s. CV below 0.000005 prints as 0.00000.

A = distributed damping with Lagrangian shoes. B = MUSCL-MC transport of normalized shear z. Donor = first-order donor-cell transport. A+B = MUSCL plus both implicit damping modes.

| case | mode | mean yaw rad/s | yaw CV | lateral moment N m | ledger |
|---|---|---:|---:|---:|---:|
| default | legacy | 0.069106 | 0.08918 | -49789.1 | 3.53e-16 |
| default | A lateral, explicit | 0.069077 | 0.03102 | -50192.5 | 7.20e-15 |
| default | A both, explicit | 0.069070 | 0.02370 | -50220.3 | 3.15e-15 |
| default | A both, implicit, ζ 0.5 | 0.069070 | 0.02473 | -50216.7 | 7.69e-15 |
| default | B donor on j | 0.068875 | 0.00000 | -50946.6 | 2.23e-13 |
| default | B donor on z | 0.069218 | 0.00000 | -49884.1 | 2.44e-13 |
| default | B MUSCL on z | 0.069216 | 0.00000 | -50072.4 | 1.10e-13 |
| default | A both, implicit, ζ 0.3 | 0.069077 | 0.03109 | -50192.2 | 2.66e-15 |
| default | A both, implicit, ζ 1.0 | 0.069077 | 0.01765 | -50239.0 | 4.05e-15 |
| default | A+B | 0.069216 | 0.00000 | -50072.4 | 1.09e-13 |
| 60 Hz | legacy | 0.068838 | 0.20414 | -48106.7 | 8.04e-16 |
| 60 Hz | A+B | 0.069226 | 0.00000 | -50049.8 | 1.58e-14 |
| f32 | legacy | 0.069105 | 0.08890 | -49795.0 | 1.01e-05 |
| f32 | A+B | 0.069216 | 0.00000 | -50072.1 | **1.24e-04** |
| f32, compensated ledger | A+B | 0.069216 | 0.00000 | -50072.1 | 3.76e-08 |
| 60 Hz, K 0.005 | legacy | 0.068704 | 0.13041 | -50376.8 | 6.94e-17 |
| 60 Hz, K 0.005 | B MUSCL | 0.068848 | 0.12720 | -50312.7 | 2.08e-16 |
| 60 Hz, K 0.005 | A+B | 0.068869 | 0.00000 | -51084.6 | 4.94e-14 |
| 30 t firm | legacy | 0.054328 | 0.08377 | -174432.4 | 1.28e-15 |
| 30 t firm | A both, implicit | 0.054405 | 0.02373 | -175192.8 | 1.33e-14 |
| 30 t firm | B MUSCL | 0.054517 | 0.00000 | -174962.4 | 1.34e-13 |
| 30 t sandy loam | legacy | 0.054268 | 0.06626 | -126399.7 | 1.57e-15 |
| 30 t sandy loam | A+B | 0.054394 | 0.00000 | -126547.1 | 3.72e-13 |
| K 0.1 | legacy | 0.068299 | 0.28078 | -41575.4 | 3.44e-16 |
| K 0.1 | B MUSCL | 0.071056 | 0.00000 | -43979.1 | 4.15e-15 |
| 2 t, μ 0.3 | legacy | 0.125597 | 0.05448 | -1855.6 | 3.14e-16 |
| 2 t, μ 0.3 | B MUSCL | 0.125436 | 0.00000 | -1858.2 | 7.00e-14 |
| 40 t | B MUSCL | 0.048571 | 0.00000 | -263717.9 | 1.93e-13 |
| 0.6 m/s | B MUSCL | 0.415400 | 0.00000 | -50034.5 | 3.83e-14 |
| −0.1 m/s | B MUSCL | -0.069216 | 0.00000 | 50072.4 | 1.10e-13 |
| 0.05 m/s | B MUSCL | 0.034607 | 0.00000 | -50076.1 | 4.37e-13 |
| one track stopped, 60 s | legacy | 0.034145 | 0.14429 | -48138.3 | 2.69e-15 |
| one track stopped, 60 s | B MUSCL | 0.034589 | 0.00000 | -49962.8 | 8.35e-14 |

The independent bristle reference for the default pivot is yaw 0.069174 rad/s and lateral moment −50187.6 N m (Wong–Chiang: −50515.6 N m). MUSCL differs from the bristle lateral moment by −0.230 %, legacy by −0.794 %, and donor-cell transport of the shear displacement j by +1.512 %. MUSCL lateral-moment errors against the bristle reference were −0.235 % (30 t firm), −0.199 % (2 t, μ 0.3), −0.249 % (40 t) and −0.179 % (K 0.1). Donor-cell transport of j reached +2.401 % on the 2 t case and +3.612 % at K 0.1, so it is rejected as the default. The legacy 2 t, μ 0.3 case also reproduced the closure defect, 1.209e-3 > 1e-3; MUSCL reduced it to 6.706e-17.

Other checks:
- Reversal, braking and a 10 s hold on flat firm ground (f64 legacy, B and A+B; f32 A+B): all finite; hold drift at most 0.0001 mm. This was not a slope test.
- μ = 0: B and A+B produced identical hashes. One-shoe tracks and a five-second 8 m/s, 60 Hz, 80-shoe run remained finite; those are robustness checks only.
- Straight drawbar with a 20 kN opposing force at belt speeds 0.1 and 1.0 m/s (f64): mean track force was 19,997.53–20,000.00 N across legacy, B and A+B. For B and A+B, the difference between mean force and the mean instantaneous Janosi–Hanamoto reference was 0.677 % at 0.1 m/s and 0.028 % at 1.0 m/s. The legacy low-speed comparison against instantaneous slip was unreliable in this probe, so the production drawbar test should also compare forces computed from time-averaged loads and slip.
- Timing: three sequential repetitions, f64, 0.6 m/s, 10 s each. Median ms/step: legacy 0.0256, B 0.0295 (**1.15×**), A+B 0.0371 (**1.45×**). The unoptimized combined prototype **misses the 1.25× performance gate**. It repeatedly recomputes weights and conversions; production must cache these values (section 5).

## 3. External references
Only pages fetched during this wake are cited. Note 348's [R1]–[R5] remain relevant.

- **[W1] Jolt Physics, `TrackedVehicleController.cpp` and `.h`**, https://raw.githubusercontent.com/jrouwe/JoltPhysics/master/Jolt/Physics/Vehicle/TrackedVehicleController.cpp and https://raw.githubusercontent.com/jrouwe/JoltPhysics/master/Jolt/Physics/Vehicle/TrackedVehicleController.h . Each contacting wheel receives longitudinal friction relative to its ground body, limited by friction times suspension impulse; a second pass applies lateral friction at each wheel. Braking is limited so it does not accelerate the vehicle. This supports distributing track forces along the patch and keeping belt reactions coupled.
- **[W2] Project Chrono, tracked vehicles**, https://api.projectchrono.org/group__vehicle__tracked.html and https://raw.githubusercontent.com/projectchrono/chrono/main/src/chrono_vehicle/tracked_vehicle/ChTrackedVehicle.h . Chrono represents a track assembly with individual shoes and offers bushing-based and ANCF continuous bands. Those models are much more detailed; Nim's fixed cells are a reduced continuous patch.
- **[W3] Project Chrono, tire models**, https://api.projectchrono.org/wheeled_tire.html , and **TMeasy header**, https://raw.githubusercontent.com/projectchrono/chrono/main/src/chrono_vehicle/wheeled_vehicle/tire/ChTMeasyTire.h . Chrono's Pacejka model adds transient contact-patch slip states. Its transient Fiala model uses slip states to improve behavior at slow to zero forward speed. TMeasy uses simplified standstill handling based on Dahl friction with damping. Nim already stores history-dependent bristle shear; transport the same bounded bristle variable rather than replacing the constitutive law.
- **[W4] MathWorks, Combined Slip Wheel 2DOF**, https://www.mathworks.com/help/vdynblks/ref/combinedslipwheel2dof.html . The block uses first-order dynamics parameterized by relaxation length and has a separate low-velocity tolerance, VXLOW (default 1 m/s). Do not introduce such a speed threshold into Nim's track model, because precision-positioning speeds are themselves below 1 m/s.
- **[W5] MuJoCo computation**, https://mujoco.readthedocs.io/en/stable/computation/index.html . Implicit integration restricts damping terms to dissipative signs. Its soft friction constraints can allow slow slip while sticking, which optional NoSlip post-processing suppresses. This supports an implicit damping solve and separate parked-holding tests.

Local tire code agrees: `stepRelaxationAndWheelSpin` in universal-vehicle-tire3d-nim uses exponential relaxation and cosine-faded low-speed carcass damping, and limits combined slip and damping by the friction ellipse. That tire law is not a distributed track model.

## 4. Proposed numerical method

### 4.1 Continuous transport
- In the new mode, cell centres are fixed at `x_k = L/2 − (k + 1/2) pitch`. Keep `ring.phase = 0` and `ring.transitions = 0`. Existing `shoeXFromFront` then returns these centres without changing legacy indexing. A new ring starts at phase zero.
- If belt displacement is exactly zero, leave shear unchanged. Otherwise orient cells from the leading edge according to the sign of belt speed; reversal only changes that orientation.
- Transport **normalized bristle shear** `z = j (1 − exp(−|j|/K)) / |j|`, to which shoe stress is proportional. Transporting j produced a larger moment bias in the prototype.
- Courant number `C = |belt| h / pitch`. First shift by `min(floor(C), n)` whole cells in one linear pass, inserting zero at the leading edge; if C ≥ n, clear all cells. Apply the remaining fraction f ∈ [0, 1) with MUSCL.
- For transport toward increasing oriented index, the face value from cell i to i+1 is `F_i = z_i + ½(1 − f) s_i`, and `z_k' = z_k + f (F_(k−1) − F_k)`. The inflow face into the leading cell is zero. Beyond the trailing edge, use the last cell as the ghost value.
- Componentwise MC slope: `s_i = minmod(½(z_(i+1) − z_(i−1)), 2(z_i − z_(i−1)), 2(z_(i+1) − z_i))`. Convert back to j with the same magnitude limits as `plasticShearStep`.
- Keep `plasticShearStep` for accumulating slip. On liftoff retain the existing release of shear energy; an airborne track in the new mode keeps its cells fixed.
- Book the change in elastic shear energy over transport, `U_before − U_after`, into `exitDissipation`. This includes energy carried out of the patch and mixing loss. Set `exitX`/`exitY` to the shear carried by the trailing-edge flux. Check separately that cumulative transport does not create energy beyond round-off.

### 4.2 Implicit modal damping
Evaluate contacts, pressure, shear and the existing mean-slip damper for both tracks first. Then evaluate the new yaw damper, and only then run both sprocket drives. The drive is currently inside the per-track loop (`world_tracked.nim` lines 547–592). Moving the two drive evaluations after the contact loop preserves legacy behavior because one track's drive does not affect the other track's contact evaluation.

Modes: 0 = lateral yaw of the left track, 1 = lateral yaw of the right track, 2 = differential longitudinal slip.
- Shoe weight `w_k = area · tauLimit(soil, p_k) / K` (initial shear stiffness).
- Centre each track's positions by weight: `x̄ = Σ w_k x_k / Σ w_k`, `q_k = x_k − x̄`, `K_s = Σ w_k q_k²`. Modal rate `g_s = Σ w_k q_k u_y,k / K_s`. Compute slip per shoe relative to the ground under its nearest contacting wheel.
- For the longitudinal mode, use each track's weight `W_s = Σ w_k` and weighted mean longitudinal slip. Let `a_s = −(y_s − ȳ)`, where ȳ is the W-weighted mean. `K_2 = Σ W_s a_s²`, `g_2 = Σ W_s a_s ū_x,s / K_2`. Disable this mode unless both tracks are loaded.
- Disable any mode with zero weight or zero centred second moment, including a one-shoe track's lateral mode and zero friction.
- Distribute each unit modal force λ_m proportionally to weight times centred coordinate, divided by K_m. Each mode's forces sum to zero and do work λ_m g_m.
- Let `K_total` be the sum of active modal stiffnesses and `I` the chassis inertia about the load-weighted ground normal. Set `C_m = 2 ζ_y K_m sqrt(I / K_total)`. Sharing damping across modes gives equivalent total damping `2 ζ_y sqrt(I K_total)` and avoids doubling it.
- Solve the fixed 3×3 system `(Id + h diag(C) A) λ = −diag(C) (g − g_f)`, where A_ij is the chassis response of mode i to the unit wrench of mode j. Add belt mobility for free belts; treat driven belts as servo-held. Inactive modes are identity rows. Use deterministic pivoting.
- The prototype's implicit matrix uses only the chassis (plus free belts). Production should also include dynamic-ground inverse mass and inertia so a light moving platform is stabilized. That extension was not prototyped and is covered by S87-5.
- Apply lateral forces at each shoe and equal-and-opposite reactions through `addTrackedReaction`. Apply longitudinal forces at each track centre, adding them to both `st.fx` (belt reaction and drive feed-forward) and `st.dampX` (existing belt-work ledger).
- After computing forces, update filters with the existing `updateHighPass` and `damperTauF` (default 0.5 s). Average the two tracks' time constants for the longitudinal mode. At constant slip the high-pass component vanishes.
- Reset a track's lateral filter to zero when that track loses contact; reset the longitudinal filter when either track loses contact. Sleeping vehicles keep their state, as in the existing early return.
- No speed-dependent switching. Retain the existing damper convention for friction limits: the new damper is zero when soil friction capacity is zero. Record peak tangential forces during the adversarial sweep; do not add an untested clipping rule.

### 4.3 f32 ledger
The uncompensated f32 A+B ledger reached 1.24e-4, above Note 348's proposed 1e-4. Compensated (Kahan) summation of the eleven accumulating ledger fields reduced the default f32 A+B residual to 3.76e-8 while leaving the printed motion unchanged. Use compensation only for the new mode, preserve legacy arithmetic, and persist and hash the compensation remainders because they affect future ledger values.

## 5. API and compatibility proposal
```nim
# cg/universal_track_terramechanics_nim, proposed 1.1.0
type
  YawDamper*[T: SomeFloat] = object
    lateral*, longitudinal*: T   ## low-pass modal slip rates [1/s]

proc advanceFixedCells*[T: SomeFloat](r: var ShoeRing[T]; vBelt, h, kShear: T;
    scratch: var openArray[T])   ## preallocated scratch; no allocation
func modalYawDamping*[T: SomeFloat](zeta, stiffness, totalStiffness, inertia: T): T

# src/nim_physics/dynamics
type
  TrackSoilResponse* = enum
    tsrContinuousYaw = 0     ## new default
    tsrLegacyDiscrete = 1    ## Slice 84–86 behavior

proc setTrackedSoilResponse*[T: SomeFloat](w: var PhysicsWorld[T]; idx: int32;
    mode: TrackSoilResponse; yawDamperZeta: T = T(0.5))
```
- Store configuration once per vehicle on `TrackedVehicle[T]`, because the longitudinal mode couples both tracks: `soilResponseCode: uint8`, `yawDamperZeta: T`, `yawDampingConfigured: bool`, `hasAdvanced: bool`, one `YawDamper` per track and ledger compensation remainders. Store the longitudinal filter in the first track's `YawDamper.longitudinal` and keep the second track's longitudinal field zero. An unsigned byte avoids adding enum support to the generic codec.
- `makeCrawler` signatures remain unchanged. `addTrackedVehicle` initializes an unconfigured, zero-valued yaw damping ratio to 0.5 and then sets `yawDampingConfigured`. For a directly constructed vehicle that intentionally uses zero, set `yawDampingConfigured = true` together with `yawDamperZeta = 0`; a nonzero directly supplied value is preserved. After registration, zero always means disabled yaw damping.
- The setter rejects invalid indices, unknown modes, and nonfinite or negative ζ with `ValueError`, before changing anything. Changing only ζ is allowed at any time and preserves filters. Changing transport mode is allowed only while `hasAdvanced` is false; set that flag after the vehicle's first tracked substep. This permits a vehicle added to an already-running world to be configured before its own first step. Wake the vehicle if the setter changes its configuration.
- Reports: keep `mzLateral` as the shear-only lateral moment so Slice 85 reference comparisons remain valid. Add report-only `TrackReport.yawDamperTorque`. Include the new torque in `mz`, lateral damper forces in `fy`, and longitudinal damper forces in `fx`. Work on chassis, belts and ground goes through the existing damper ledger. Closure on firm ground is `abs(Σ mean mz) / abs(mean couple)`; sandy loam adds compaction yaw to the numerator.
- Allocate per-track scratch in `addTrackedVehicle` and exclude it from snapshots and hashes. Cache shoe weights and normalized shear and fuse transport passes. The build must meet the 1.25× median performance gate; do not relax it silently.
- Snapshots: write **TRKV v2**. Keep the base body layout of v1 by excluding all new fields from the generic base traversal, then append a trailer with a vehicle count and, per vehicle, configuration, filters and compensation remainders. Read v1 by allocating scratch and setting legacy mode with zero filters and compensation. Reject unknown versions, invalid mode codes, negative damping, wrong counts and nonfinite values atomically on the decoding stage.
- Hashing: `hashTrackedSystem` recursively hashes object fields. Skip all new fields for legacy vehicles so their hashes remain identical to 335d957. Hash every persistent new field for vehicles using the new mode. Non-tracked worlds remain bit-identical.

### Baseline fixtures
Generated from the unmodified 335d957 sources: 11 t firm crawler, 240 Hz, 1 s settle, then 3 s counter-rotation at ±0.1 m/s; continue for another 1 s.

| precision | file | bytes | hash at save | hash after +1 s |
|---|---|---:|---:|---:|
| f64 | `tests/fixtures/slice87_trkv_v1_f64.bin` | 5696 | 6970782868923073665 | 10456215240930022711 |
| f32 | `tests/fixtures/slice87_trkv_v1_f32.bin` | 3152 | 14617491075248615435 | 7390893468640345350 |

SHA-256: f64 `808ca020fe46874ce5cabd750ebe34392fb9f634427bd7d7f8b2618c0b5812bd`; f32 `ca8b35d24072dd39041502190472cf6050b58a3729b39c42f19623ffeb3f870d`. The isolated prototype in legacy mode reproduced these hashes.

## 6. Cartograph
`.cartograph/library` and `.cartograph/departments` were already linked. Current scan: 79 current widget manifests (209 including history). The only department, woodworking, has no relevant physics widget.

| widget | fit |
|---|---|
| **universal-track-terramechanics-nim 1.0.0** | Direct fit; installed source is identical to the registry. Extend to 1.1.0 with fixed-cell transport and modal damping kernels; import from `src/`. Preserve `advanceBelt` for legacy. |
| **universal-vehicle-tire3d-nim 1.1.1** | Keep soil parameters and tire behavior unchanged. Its low-speed relaxation and friction-ellipse damping are conceptual references. |
| universal-vof-transport3d-nim 1.1.0 | Conservative 3-D donor-cell transport; not a drop-in 1-D bristle kernel. |
| universal-hertz-mindlin-contact-nim 1.1.0 | Point-contact laws; not needed for track shear. |
| universal-heightfield3d-nim 1.0.0, universal-bench-stats-nim 1.1.0, universal-binary-codec-nim 1.0.0 | Reuse for terrain, timing and snapshots. |

No existing widget provides fixed-cell tracked shear transport. The shared library was not edited; no production deployment, release or merge.

## 7. End-to-end `step()` test plan
Run dynamic tests in **f32 and f64** through `PhysicsWorld.step()`, with `stepParallel()` for determinism. Use the same cases for both precisions and measure raw simulated yaw.

- **S87-1 restored low-speed gates.** Keep all 54 S85-6 cases: (mass, L, gauge, width) = {(2 t, 1.5, 1.2, 0.25 m), (11 t, 2.67, 2.2, 0.38 m), (40 t, 4.0, 2.8, 0.7 m)} × belt {0.1, 0.6, 2.0 m/s} × μ {0.3, 0.8} × steering {−1, −0.5, 0}. Require CV ≤ 0.02 and closure ≤ 1e-3 for every case. Delete `LowSpeedCvCeiling` and the known-unmet branch in `tests/test_slice85_sweep.nim`. That file's recorded runtime is 283.5 s; modify and shard it instead of duplicating all 108 runs across precisions.
- **S87-2 steady accuracy.** Add 0.1 m/s cases for 11 t, 30 t and 2 t to the independent reference comparison. Mean yaw within 1 % of the independent bristle reference. Preserve the existing stricter gates: Wong–Chiang ratio ≤ 2 % relative when K/L ≤ 0.01; bristle ratio error ≤ 3e-3 absolute; sprocket torque ≤ 1 %. Keep bristle agreement at K = 0.1 m; do not require the documented nonzero Wong–Chiang gap of S85-4 to remain the same size. Straight drawbar at 0.1 and 1.0 m/s: steady traction within 1 % of Janosi–Hanamoto and mean traction within 0.5 % of legacy. Kernel checks: zero belt speed leaves state unchanged; forward/backward symmetry; Courant 0.3, 1, 1.7 and > n; bounded |z|.
- **S87-3 disturbance rejection.** During a steady 0.1 m/s pivot, apply an external yaw torque of `0.02 · I_yaw / 0.1 s` for 0.1 s (about 0.02 rad/s impulse). Over 3–5 s after the pulse, CV ≤ 0.02. Compare against an identical unperturbed run: RMS yaw perturbation over 3–5 s after the pulse must be smaller than over its first 2 s.
- **S87-4 transitions and holding.** Reverse from +0.1 to −0.1 m/s; brake on a 5° slope and hold 10 s, with sleeping enabled and disabled. Drift relative to ground ≤ 5 mm and ≤ legacy drift + 1 mm. Lift the crawler and verify released shear and reset filters; land and verify finite state and ledger closure. Wake through a changed control command.
- **S87-5 moving ground.** Slow pivot on a kinematic platform translating at 0.2 m/s and rotating at 0.01 rad/s, and on a 100 t dynamic platform. Platform-relative CV ≤ 0.02 and closure ≤ 1e-3. Extend the existing gravity-free dynamic-platform test in `tests/test_slice84_tracked.nim` to slow counter-rotation: total linear and angular momentum conserved to 1e-5 relative (f64) and 1e-3 (f32).
- **S87-6 energy and allocations.** Check every substep: ledger residual ≤ 1e-10 f64 and ≤ 1e-4 f32, with a small absolute floor only when total energy flow is near zero (1e-8 J f64, 1e-2 J f32). Cumulative damper dissipation ≥ −1e-6 of energy flow (f32: −1e-4); same sign check for cumulative transport loss. Zero allocations per steady step after warmup. Planted 1 % force leak (`plantedLeak`) must fail the ledger or momentum check; planted +5 % lateral stress (`plantedLateralScale`) must fail a reference-moment gate.
- **S87-7 determinism and snapshots.** Bit-identical hash streams for a serial run, serial rerun, and 1-, 4- and 8-worker `stepParallel()`, separately for each precision. Use two crawlers so parallel work is present. Save during continuous transport, during reversal and after liftoff; restore and continue bit-identically. Load the committed TRKV v1 fixtures and match the legacy continuation hashes above. A newly created legacy world matches the same baseline hashes. Corrupted v2 data is rejected without changing the world.
- **S87-8 legacy negative control.** Legacy mode reproduces the default low-speed violation (11 t firm, 0.1 m/s, CV > 0.02), proving S87-1 detects the defect.
- **S87-9 performance and packaging.** Median step time for a 20-shoe crawler ≤ 1.25× legacy, measured with alternating runs in the same process; `nimble verify_pkg` passes in all modes, and `nimble install` remains green.

### Adversarial sweep
Use a deterministic reduced design instead of duplicating the 283.5 s S85-6 sweep. Seed a local RNG with 34587 and generate **48 cases per precision**, identical for f32 and f64, ensuring every listed value occurs at least twice:
- geometry/mass: the three S85-6 geometries above plus the 30 t scene geometry (3.6 m, 2.4 m, 0.6 m);
- signed belt speed {0, ±0.01, ±0.05, ±0.1, ±0.3, ±0.5, ±2, ±8 m/s};
- friction/terrain: firm μ {0, 0.15, 0.3, 0.8, 1.2} and sandy loam;
- steering {−1, −0.5, 0, 0.5};
- shoes {1, 2, 5, 20, 21, 80};
- timestep {60, 120, 240, 480 Hz}; additionally repeat four nominal cases with two substeps;
- K {0.005, 0.025, 0.1 m}; yaw ζ {0, 0.5, 1}.

Add five named cases with default ζ 0.5: default 11 t pivot at 240 Hz and 60 Hz; 11 t at 60 Hz with K = 0.005; 30 t sandy loam; 80 shoes at 8 m/s and 60 Hz. In every fourth generated case, reverse the commands halfway through.

Every case: finite state, normalized shear |z| < 1, closed energy ledger, and zero allocations after warmup. For steady turning with |belt| ≥ 0.05 m/s and ≥ 20 shoes, μ > 0 and default or nonzero yaw damping, require CV ≤ 0.02 and closure ≤ 1e-3 at **all tested rates, including 60 Hz**. Run μ = 0 as a robustness case. If |mean yaw| < 0.005 rad/s, require absolute yaw standard deviation ≤ 0.001 rad/s instead of CV; when the mean drive couple is near zero, normalize closure by the sum of absolute mean track moments, skipping only if that is also zero. Steady duration is max(20, 1.5 L / slowest moving belt + 6) s, measuring the last 5 s. Stopped, ±0.01 m/s, reversal and degenerate-shoe cases run for up to 10 s as robustness cases; reversal cases can additionally check recovery in the final 5 s of a full steady run. Cases with ζ = 0 are robustness-only. Invalid inputs (NaN, ±Inf, negative ζ, invalid enum, invalid handle) must be rejected atomically. One- and two-shoe tracks must not divide by zero.

Shard the existing S85-6 sweep and the new files `tests/test_slice87_lowspeed_yaw.nim`, `tests/test_slice87_sweep.nim` and `tests/test_slice87_scene.nim` to at most 30 worker-seconds per shard where practical. Any full `nimble test` must run through `/workspace/nim-physics-publish/publish.sh run-locked -- nimble test`.

## 8. Proof-of-viability scene
`examples/crawler_precision_positioning.nim`: **190 s at 240 Hz = 45,600 steps**, f32 and f64, serial `step()`, 4-worker `stepParallel()` and a serial rerun. A separate 8-worker run checks determinism. The duration is 10 s longer than Note 348 because the previous 20 s one-track turn was shorter than one 36 s belt transit of the 30 t crawler. Each turning phase now lasts 46 s.

- Crawler A: 30 t excavator undercarriage (L 3.6 m, gauge 2.4 m, width 0.6 m) at the origin on a flat sandy-loam heightfield, aligning itself beside a trench represented by a marked target heading.
- Crawler B: 11 t carrier (L 2.67 m, gauge 2.2 m, width 0.38 m), 40 m away along z, on a separate 20 m × 20 m kinematic platform with firm friction μ = 0.8. The platform translates along +z at a constant 0.03 m/s. B mirrors A's commands.
- At t = 101 s, outside `step()`, place one 200 kg box (0.6 × 0.6 × 0.6 m) in front of each crawler, aligned with its current heading, leaving a 0.6 m gap between the crawler front and the box. This keeps the boxes out of the preceding pivots. Give each box the initial velocity of its supporting ground. At t = 121 s, record box displacement and remove both boxes outside `step()`, so they do not affect the following one-track turn. Exclude placement and removal from stepping allocation counts.

| time s | command |
|---|---|
| 0–3 | settle |
| 3–49 | slow counter-rotation, left −0.1, right +0.1 m/s |
| 49–52 | brake |
| 52–98 | opposite slow counter-rotation, left +0.1, right −0.1 m/s |
| 98–101 | brake |
| 101–121 | creep straight at 0.1 m/s into the box |
| 121–167 | one-track turn, left 0, right +0.1 m/s |
| 167–177 | reverse both tracks at −0.6 m/s |
| 177–190 | brake and hold |

Save a snapshot at 80 s and restore into a second world for continuation.

Required results:
- No nonfinite values; energy ledger ≤ 1e-10 (f64) and ≤ 1e-4 (f32) at every substep; zero steady-state allocations inside stepping.
- During 39–49 s, 88–98 s and 157–167 s: yaw CV ≤ 0.02 and yaw-moment closure ≤ 1e-3 for both crawlers, measured relative to each crawler's ground.
- Mean yaw in those windows within 2 % of the independent bristle reference, including cohesion for sandy loam. Turning resistance within 2 % of Wong–Chiang on firm ground.
- At the end of the second pivot, heading relative to the initial platform-relative heading within 5° of zero.
- Straight creep: unintended heading change ≤ 1° for each crawler. Each box moves at least 0.2 m relative to its ground; box contact penetration ≤ 1 cm. Crawlers remain on their supporting surfaces.
- Final 5 s: both crawlers nearly stopped relative to their ground (speed ≤ 0.01 m/s, |yaw rate| ≤ 0.005 rad/s).
- f32 and f64 mean yaw rates agree within 1 %; final headings within 2°.
- All hash streams bit-identical across serial, repeated, parallel and restored runs of the same precision.
- Report median and p95 step time; median ≤ 1.25× a legacy run of the same scene.
- The committed regression test runs a shortened version for smoke and determinism checks; the full 190 s scene, with every gate, must pass before Slice 87 is declared viable.

## 9. Left for cycle 346 (final freeze)
1. Freeze the combined method and the exact API/field names, including the direct-construction convention for zero yaw damping.
2. Freeze TRKV v2 trailer layout and the choice to include dynamic-ground mobility in the implicit matrix.
3. Confirm the seeded 48-case sweep list, test sharding and the revised 190 s scene geometry.
4. Carry the prototype's 1.45× timing as a build risk: performance optimization is mandatory to meet 1.25×.

Build remains planned for cycle 347.
