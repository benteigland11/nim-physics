# 348 — Slice 87 research (Cycle 344, Slot 0, Odd Hardening Track): low-speed tracked-vehicle yaw oscillation (OQ-S85-4)

Date: 2027-01-01 (morning, CST). Base: `main` at 889acc5. No Slice 87 candidate was queued before this wake. Publisher status was checked before the wake; nothing was pushed, and no full test suite was run.

## 1. Question and selection
**OQ-S85-4:** all 18 low-speed cases (belt 0.1 m/s) of the S85-6 sweep missed the steady-turning gates. Yaw CV reached 0.162 against 0.02, and yaw-moment closure reached 1.21e-3 against 1e-3 (Note 342). Those cases currently pass under a non-regression CV ceiling of 0.2. How can low-speed turning meet the same gates as higher-speed turning without biasing traction, turning moments or energy?

Selected because it is a known, explicitly unclaimed physical defect in a realistic feature. Note 342 suggested a finer shoe pitch or sub-shoe pressure interpolation; the probes below show that finer pitch alone does not solve it.

Deferred alternatives: **OQ-S85-3**, the full-suite time budget. Slice 86 took 952.1 s (target 600 s, limit 660 s). `build/test_runs/history.jsonl` records 2228.4 s compile and 5359.6 s run worker-seconds for Slice 86, versus 1224.3 s and 4295.9 s at Slice 85 (693.9 s). This is the leading alternative and should be the next hardening candidate. Slice 86 hydraulics findings (OQ-S86-1, -3, -4, -5, -9, -12, -13) also remain open.

## 2. Current implementation
- Each default crawler track has 20 Lagrangian shoes. `advanceBelt` moves them continuously along the patch and, when a shoe centre crosses a boundary, replaces a whole loaded shoe with a fresh one. For L = 2.67 m the pitch is 0.1335 m; at 0.1 m/s a shoe passes every 1.335 s (0.749 Hz).
- `world_tracked.nim` lines 455–523: the high-pass shear damper uses only the **mean** slip of each track (`meanUx`, `meanUy`) and applies one force at the track centre. In a pure yaw oscillation the lateral slip deviation is approximately linear in x and opposite at the two ends of a track, so its mean cancels. The existing damper therefore cannot oppose most of that yaw mode.
- Note 336: damping raw slip (Kelvin–Voigt) biased steady traction by up to −23.6 % at ζ = 1; the high-pass form kept steady error ≤ 2.1e-4. Any new damping must retain that property.

## 3. Local probes (real `step()`, baseline 889acc5)
Scratch probes: `/workspace/nim-physics-cycle344/probe.nim` and `probe2.nim` (outside the repository; rebuild against this baseline to reproduce). 11 t crawler, L 2.67 m, gauge 2.2 m, width 0.38 m, counter-rotating belts, 1 s settle, then max(20, 1.5 L/|belt| + 6) s. Statistics use the last 5 s. Shoe count was changed only in this scratch probe by reinitialising the rings after world creation. Unless stated otherwise: f64, firm ground, μ = 0.8, K = 0.025 m, 240 Hz, ζ = 0.5, 20 shoes. Peak frequency is the largest component on a 0.2 Hz grid.

| case | mean yaw rad/s | yaw CV | peak Hz |
|---|---:|---:|---:|
| 0.1 m/s, 20 shoes | 0.06911 | 0.0892 | 3.0 |
| 0.1 m/s, 40 shoes | 0.06913 | 0.0885 | 3.0 |
| 0.1 m/s, 80 shoes | 0.06912 | 0.0855 | 3.0 |
| 0.1 m/s, 21 shoes | 0.06922 | 0.0764 | 3.2 |
| 0.1 m/s, ζ = 0 | 0.06907 | 0.1248 | 3.0 |
| 0.1 m/s, ζ = 1 | 0.06911 | 0.0718 | 3.0 |
| 0.1 m/s, f32 | 0.06911 | 0.0889 | 3.0 |
| 0.1 m/s, 60 Hz | 0.06884 | 0.2041 | 3.0 |
| 0.1 m/s, 480 Hz | 0.06911 | 0.0815 | 3.0 |
| 0.1 m/s, K = 0.005 m | 0.06882 | 0.0173 | 6.0 |
| 0.1 m/s, K = 0.1 m | 0.06830 | 0.2808 | 1.4 |
| 0.1 m/s, sandy loam, 20 shoes | 0.06900 | 0.0611 | 2.2 |
| 0.1 m/s, sandy loam, 80 shoes | 0.06906 | 0.0290 | 3.0 |
| 0.05 m/s | 0.03448 | 0.1591 | 3.0 |
| 0.2 m/s | 0.13833 | 0.0491 | 3.0 |
| 0.3 m/s | 0.20754 | 0.0245 | 2.2 |
| 0.6 m/s | 0.41515 | 0.0065 | 4.4 |

Findings:
1. Refining from 20 to 80 shoes reduced the relative standard deviation of the lateral-shear moment from 0.0232 to 0.0120, but firm-ground yaw CV only from 0.0892 to 0.0855. The default case had a peak-to-peak yaw variation of 41.5 % of the mean. The dominant frequency stays near 3 Hz at low speed on firm ground, while shoe-pass frequency changes with shoe count and speed.
2. The frequency scales approximately as K^(−1/2). With the initial shear stiffness τ_max/K, total k = μmg/K. For the crawler box, I_yaw ≈ 14,188 kg m². At K = 0.025 m, lateral stiffness k L²/12 alone gives 1.91 Hz; adding the longitudinal differential stiffness k (B/2)² (locked belts) gives 3.34 Hz. The combined estimate is 7.46 Hz at K = 0.005 m and 1.67 Hz at K = 0.1 m. This supports the interpretation of a weakly damped elastic yaw mode excited by shoe entry and exit; it is an estimate, not a full linearisation.
3. The mean yaw rate is almost unchanged across shoe counts, so the steady model itself is consistent.
4. At 60 Hz the baseline CV is 0.2041, above even the current 0.2 ceiling. Coarse timesteps must be part of the adversarial sweep.
5. Baseline f32 ledger residual was 1.01e-5 in this single probe (f64 ≤ 6.2e-15 across the first probe); f32 gates must allow existing round-off.

## 4. External references
Only pages actually fetched in this wake are cited.

- **[R1] Focchi et al., "Pseudo-Kinematic Trajectory Control and Planning of Tracked Vehicles", arXiv:2409.18641v3**, https://arxiv.org/abs/2409.18641 . Section 2.1 uses a brush-bristle model and sums patch forces and moments over a discretised track (eqs. 1–9). Its steady shear integral starts at the leading edge and divides by belt speed (eqs. 2–6). This is a useful independent steady reference, but dividing by belt speed makes it unsuitable as the transient update for stopped belts, parked vehicles on slopes, or reversals. Nim Physics should retain history-dependent shear state.
- **[R2] Jolt Physics, `TrackedVehicleController.h` and `TrackedVehicleController.cpp`**, https://raw.githubusercontent.com/jrouwe/JoltPhysics/master/Jolt/Physics/Vehicle/TrackedVehicleController.h and https://raw.githubusercontent.com/jrouwe/JoltPhysics/master/Jolt/Physics/Vehicle/TrackedVehicleController.cpp . Jolt applies friction at individual wheels, with separate longitudinal and lateral friction, and solves velocity constraints limited by friction. Lateral friction is applied separately at each wheel. This distributes corrective forces along the track, unlike a single centre force. Jolt is a gameplay model here and is not a terramechanics accuracy reference.
- **[R3] Project Chrono, "Track shoe models"**, https://api.projectchrono.org/tracked_shoe.html . Chrono offers discrete single-pin and double-pin shoes, where each shoe is a separate body, and continuous-band alternatives (bushing and ANCF). Nim's 20 cells represent a reduced continuous patch by default; preserving an optional legacy discrete path lets users compare the two.
- **[R4] R. J. LeVeque, "Finite Volume Methods for Hyperbolic Problems: TVD Methods and Limiters"**, https://faculty.washington.edu/rjl/slides/fvmhp/fvmhp11_tvd.pdf . Describes flux updates and slope limiters (minmod, MC) that give second-order accuracy on smooth data while limiting oscillations. Relevant if shear is moved to fixed chassis cells.
- **[R5] MuJoCo computation documentation**, https://mujoco.readthedocs.io/en/stable/computation/index.html . `implicitfast` uses an effective metric M + h D + h² K, restricting damping and stiffness to dissipative signs. This supports using a small implicit correction for the new yaw damping at coarse steps, with a positive semidefinite damping term.

## 5. Candidate fixes
**A — distributed high-pass yaw damping (preferred first candidate).** For each track, measure the lateral-slip gradient
`g = Σ_k x_k u_y,k / Σ_k x_k²`, filter it with the existing first-order low-pass (`τ_f = 0.5 s`), and apply a torque `-C (g − g_f)`. Distribute that torque as lateral shoe forces proportional to `x_k`. Use zero-mean, load-weighted positions so the distributed forces sum to zero. On the lateral shoes this torque produces no belt reaction.
Add a second mode for the differential longitudinal slip between the two tracks, with equal and opposite reactions on the two belts, booked in the existing damper ledger. This second mode matters because the frequency estimate above includes both lateral and longitudinal stiffness.
Compute stiffness from the initial shear stiffness τ_max/K (loaded shoes only), not the sliding tangent stiffness, and yaw inertia about the ground normal. Start with ζ_y = 0.5 and compare 0.3, 0.5 and 1.0. At constant slip the filters converge and the added torque vanishes.
Use a coupled small implicit solve (or a bounded subdivision) at coarse steps so the 60 Hz case remains stable; retain an explicit stability guard if the implementation stays explicit. No speed-dependent switch is proposed, to avoid a discontinuity near 0.5 m/s.

**B — fixed Eulerian cells with continuous transport.** Keep cells fixed to the chassis and transport shear by a fractional belt displacement each substep. Donor-cell transport for Courant number C = |v_b| h / pitch ≤ 1: `j'_k = (1 − C) j_k + C j_upstream`, with zero shear entering at the leading edge. This removes the discrete replacement jump. It adds numerical diffusion, which can change turning moments; use limited reconstruction [R4] if needed, and loop over whole-cell shifts when C > 1. Every outgoing shear energy must be booked.

**C — finer Lagrangian shoes.** Rejected as the sole fix: section 3 shows insufficient improvement at 2–4× the shoe count.

Decision for cycle 345: prototype A first (lateral mode alone, then both modes). If A meets all steady gates, keep Lagrangian transport. Try B, or A + B, only if A leaves excess ripple or biases steady moments. Filtering reported yaw rates is not a fix.

## 6. Cartograph
`.cartograph/` was already linked to the library and departments. Searched all 199 `widget.json` files under `.cartograph/library/` and `.cartograph/departments/`. The only department is `woodworking`; it has no relevant physics content.

| widget | fit |
|---|---|
| **universal-track-terramechanics-nim 1.0.0** (installed, identical to registry source) | Direct fit. Owns `ShoeRing`, `HighPass`, shear and pressure laws. Add pure modal-filter kernels and, if chosen, Eulerian transport as 1.1.0; move `plasticShearStep` there only if useful, since it is a reusable pure kernel. |
| **universal-vehicle-tire3d-nim 1.1.1** | Keep for soil parameters and existing tire behavior. Tire slip damping is not a drop-in distributed track model. |
| universal-vof-transport3d-nim 1.1.0 | Conservative donor-cell transport with a ledger, but coupled to a 3-D staggered MAC grid. Conceptual reference for B only. |
| universal-heightfield3d-nim 1.0.0 | Existing terrain for the viability scene; unchanged. |
| universal-bench-stats-nim 1.1.0 | Timing and allocation measurements in the viability scene. |
| universal-binary-codec-nim 1.0.0 | Existing snapshot codec for the versioned TRKV chunk. |

No separate yaw-damping or tracked-transport widget was found. Import any updated widget from `src/`; do not duplicate it. Check in locally without publishing. The independent reference solver stays in tests.

## 7. Draft module API
```nim
# cg/universal_track_terramechanics_nim, proposed 1.1.0 — pure, allocation-free kernels
type
  YawDamper*[T: SomeFloat] = object
    lateralFiltered*, longitudinalFiltered*: T   ## Low-passed modal slip rates [1/s]

func updateYawFilter*[T: SomeFloat](f: var YawDamper[T]; lateral, longitudinal, h, tauF: T)

proc advanceFixedCells*[T: SomeFloat](r: var ShoeRing[T]; vBelt, h: T;
    scratchX, scratchY: var seq[T])   ## Only if candidate B is selected; scratch preallocated

# src/nim_physics/dynamics/tracked.nim and world_tracked.nim
type
  TrackSoilResponse* = enum
    tsrStableYaw = 0,     ## New default: distributed high-pass yaw damping
    tsrLegacyDiscrete = 1 ## Slice 84–86 behavior, retained for compatibility and negative controls

# Add to TrackConfig / TrackState (exact placement frozen in cycle 346):
#   TrackConfig.soilResponse: TrackSoilResponse
#   TrackConfig.yawDamperZeta: T     ## default 0.5
#   TrackState.yawDamper: YawDamper[T]

proc setTrackedSoilResponse*[T: SomeFloat](w: var PhysicsWorld[T]; idx: int32;
    mode: TrackSoilResponse; yawDamperZeta: T = T(0.5))
# Additive report fields in TrackReport:
#   yawDamperTorque: T   ## report only; included in reported net mz
```
- Existing `makeCrawler` signatures stay unchanged and create the new default. To preserve the ability to set ζ_y = 0 explicitly, store the yaw-damper setting as an enabled flag plus a value, or settle and document the constructor convention in cycle 346; the existing initializer cannot distinguish an intentional zero ζ from an unset value.
- The setter rejects invalid handles, unknown modes, and nonfinite or negative ζ with `ValueError`, atomically. Switching transport modes during a run, if B exists, must conserve or book stored shear energy; simpler: allow transport-mode selection only before the first step.
- Reset yaw filters when the vehicle loses ground contact. On moving ground, compute slip relative to that ground and apply equal and opposite reactions.
- Energy: book all new damper work into `damperDissipation`, including belt and ground work. Include the new torque in moment-closure accounting. Define whether `mzLateral` remains shear-only (recommended, preserving the Slice 85 reference comparison) and expose the damper torque separately.
- Snapshots: write TRKV v2 with the new fields; read v1 as legacy so an old saved world continues as before. Reject unknown versions, enum values and nonfinite filter state. Hash every persistent new field. The codec enumerates object fields generically and currently has no enum case, so add explicit enum encoding or store an integer.
- Legacy mode must reproduce baseline hashes. Non-tracked worlds must remain bit-identical.

## 8. End-to-end test plan (draft gates)
All dynamic tests use real `PhysicsWorld.step()` and, for determinism, `stepParallel()`, in **both f32 and f64**. Proposed files: `tests/test_slice87_lowspeed_yaw.nim`, `tests/test_slice87_sweep.nim`, `tests/test_slice87_scene.nim`. Keep the new suite cost small (target ≤ 30 worker-s per file) because the suite is already over budget; shard only if needed.

- **S87-1 restored low-speed gates.** Run all 54 S85-6 cases: mass {2, 11, 40 t} × belt {0.1, 0.6, 2.0 m/s} × μ {0.3, 0.8} × steering ratio {−1, −0.5, 0}. Require CV ≤ 0.02 and yaw-moment closure ≤ 1e-3 **at every speed**, including 0.1 m/s. Remove `LowSpeedCvCeiling` and the known-unmet branch. Keep tests sharded or combine with existing S85-6 runs rather than duplicating the whole expensive sweep.
- **S87-2 independent steady accuracy.** Compare mean yaw, turning resistance and sprocket torque with `tests/slice85_common` (Wong–Chiang and bristle references): Wong–Chiang ≤ 2 % for K/L ≤ 0.01; bristle ≤ 1 %; sprocket torque ≤ 3 %. Straight drawbar: steady traction within 1 % of the Janosi–Hanamoto reference under uniform pressure, and within 0.5 % of the legacy engine result.
- **S87-3 disturbance rejection.** During a steady 0.1 m/s pivot, apply a 0.1 s external yaw torque. The new model must return to CV ≤ 0.02 within 3 s and its perturbation energy must not grow.
- **S87-4 transitions and static holding.** Reverse through zero, brake to a stop on a 5° slope, hold for 10 s, sleep and wake. Hold drift ≤ 5 mm and no worse than legacy + 1 mm. Lift both tracks off the ground and land; filters reset and no impulse appears.
- **S87-5 moving ground.** Repeat a slow pivot on a kinematic platform moving at 0.2 m/s and rotating slowly, and on a large dynamic platform. Same CV and closure gates in the platform frame. With gravity-free isolation and no external forces, total linear and angular momentum of crawler plus dynamic platform is conserved to 1e-5 relative (f32: 1e-3).
- **S87-6 energy and allocations.** Ledger residual ≤ 1e-10 f64 and ≤ 1e-4 f32. Cumulative damper dissipation ≥ −1e-6 of energy flow (f32: −1e-4). Zero allocations per steady step after warmup. Planted 1 % force leak and planted +5 % lateral stress must each fail a gate.
- **S87-7 determinism and snapshots.** Bit-identical hash streams for serial rerun, 1-, 4- and 8-worker parallel runs, per precision. Save during a shoe transition and during reversal, restore, and continue bit-identically. Load a committed TRKV v1 fixture and match the legacy continuation. Legacy new world matches baseline hashes. Corrupted v2 data is rejected without changing the world.
- **S87-8 legacy negative control.** Legacy mode reproduces the baseline low-speed violation (11 t firm, 0.1 m/s, CV > 0.02), proving S87-1 detects the defect.
- **S87-9 performance and packaging.** Median step time for a 20-shoe crawler ≤ 1.25× legacy; `nimble verify_pkg` passes in all modes.

**Adversarial sweep.** A deterministic full or reduced design covering: belt speed {0, ±0.01, ±0.05, ±0.1, ±0.3, ±0.5, ±2, ±8 m/s}; shoes {1, 2, 5, 20, 21, 80}; timestep {60, 120, 240, 480 Hz} plus substeps; K {0.005, 0.025, 0.1 m}; firm and sandy loam; yaw ζ {0, 0.5, 1}; abrupt reversals and unequal tracks. Use a seeded pairwise design of about 96 cases per precision, plus the named baseline regression cases, with both precisions running the same cases. At 8 m/s and 60 Hz with 80 shoes, more than one cell passes per step. Every case: finite state, energy ledger closed, shear bounded, no allocations. For steady nonzero turning with |belt| ≥ 0.05 m/s and ≥ 20 shoes at 120–480 Hz, require the strict CV and closure gates; for 60 Hz freeze the strictness in cycle 346 after probing. For near-zero mean yaw (|mean| < 0.005 rad/s), use absolute yaw standard deviation ≤ 0.001 rad/s instead of CV. Invalid inputs (NaN, ±Inf, negative ζ, invalid enum) must be rejected atomically. One-shoe and two-shoe tracks must run without division by zero.

## 9. Proposed proof-of-viability scene
`examples/crawler_precision_positioning.nim`: **180 s at 240 Hz = 43,200 steps**, f32 and f64, serial `step()`, 4-worker `stepParallel()` and a serial rerun. A separate 8-worker run checks determinism.
- Crawler A: 30 t excavator undercarriage (L 3.6 m, gauge 2.4 m, width 0.6 m) on sandy loam, aligning itself with a trench.
- Crawler B, 20 m away: 11 t carrier (L 2.67 m, gauge 2.2 m, width 0.38 m) on a wide kinematic platform with firm friction μ = 0.8. The platform translates at a constant 0.03 m/s. B mirrors A's commands.
- Timeline: 0–5 s settle; 5–55 s slow counter-rotation at ±0.1 m/s; 55–58 s brake; 58–108 s opposite slow counter-rotation at ±0.1 m/s; 108–111 s brake; 111–136 s creep straight at 0.1 m/s into a 200 kg box; 136–156 s one-track turn (inner belt 0, outer 0.1 m/s); 156–170 s reverse at 0.6 m/s; 170–180 s brake and hold.
- Save a snapshot at 80 s and restore into a second world for continuation.

Required results:
- No nonfinite values; energy ledger ≤ 1e-10 (f64) and ≤ 1e-4 (f32); zero steady-state allocations inside stepping.
- In the final 10 s of each of the two slow pivots (45–55 s and 98–108 s), and 150–156 s for the one-track turn: yaw CV ≤ 0.02 and yaw-moment closure ≤ 1e-3 for both crawlers.
- Mean yaw in those windows within 2 % of the independent bristle reference (platform-relative for B); turning resistance within 2 % of Wong–Chiang on firm ground.
- Straight creep: unintended heading change ≤ 1°. Box contact penetration ≤ 1 cm, and the box moves.
- Final 5 s: both crawlers nearly stopped relative to their ground (speed ≤ 0.01 m/s, |yaw rate| ≤ 0.005 rad/s).
- f32 and f64 mean yaw rates agree within 1 %; final headings within 2°.
- All hash streams bit-identical across serial, repeated, parallel and restored runs of the same precision.
- Report median and p95 step time and compare with legacy; median ≤ 1.25× legacy.

## 10. To finalize in cycles 345 and 346
- **Cycle 345 (probes):** implement A in an isolated copy; compare lateral-only and two-mode damping; measure whether B is also needed; check traction and turning bias, coarse 60 Hz stability, and the 30 t vehicle. Record baseline hashes and a TRKV v1 fixture.
- **Cycle 346 (spec freeze):** freeze the chosen method, API names, default values, initialization rules, snapshot migration, exact sweep cases, test sharding and the viability-scene geometry.

Build is planned for cycle 347.
