# 337 — Slice 84 Spec Freeze: Tracked Vehicles (Cycle 334, Slot 2, Even Creative Track)

**Date:** 2026-12-31 (~20:20 EST). **Status: SPEC FROZEN** for the build wake at cycle 335.
Inputs: Note 335 (design, entry-corrected shoe ring, 5.3e−5 vs Janosi–Hanamoto), Note 336 (high-pass damper, trapezoidal pressure, braked-spin moment, revised S84-4).
Code read this cycle so the spec fits the engine: `dynamics/vehicle.nim` (WheelConfig/WheelState/Vehicle/VehicleSystem), `world.nim` `stepVehiclesSubstep` (pass structure, `wheelRaycastNoAlloc`, `emLivePose`, sleep/wake policy, scratch buffers), `world_drivetrain.nim` (include-file pattern), `snapshot_drivetrain.nim` (fieldPairs codec, finite-bit checks), `benchmarks/alloc_manifest.tsv` (Slice 83 strict gate format).

## 1. Scope (v1)
In: skid-steer tracked vehicles with per-track **hydrostatic drive** (commanded sprocket speed, torque and power limits, brakes), raycast road-wheel suspension, Lagrangian shoe ring with 2D Janosi–Hanamoto shear, high-pass shear damper, trapezoidal pressure, Bekker compaction resistance, energy ledger, snapshot/hash, example, bench.
Out (deferred, honest): engine + gearbox + steering-differential driveline through `universal-drivetrain-nim` (OQ-S84-7); geometric sinkage/rut of the heightfield (OQ-S84-8); road-wheel-peaked pressure for compaction (OQ-S84-3, P2); track tension/idler dynamics; external validation (OQ-S84-5).
So v1 does **not** reuse the drivetrain widget; it reuses only the tire widget's soils. Recorded here so the vault doesn't claim reuse that didn't happen.

## 2. Widget: `universal-track-terramechanics-nim` 1.0.0 (new, pure, allocation-free after init)
Cartograph re-searched this cycle: still no track/skid-steer widget (same 62 universal widgets as Notes 335/336). Install into `cg/` and import from `src/`; no copy in `src/`.
```nim
type
  ShoeRing*[T] = object            # one track's ground patch
    length*, width*, pitch*: T
    n*: int                        # shoes on the patch, = round(length / pitch), fixed at init
    phase*: T                      # belt travel modulo pitch, [0, pitch)
    jx*, jy*: seq[T]               # shear displacement per shoe (track frame: x forward, y left)
  HighPass*[T] = object
    uf*: Vec2-like (ufx*, ufy*: T) # low-passed slip; tauF default 0.5 s
  ShoeLaw*[T] = object
    c*, phi*, kShear*: T           # from SoilParams (tire widget) or firm-ground preset (c = 0, phi = atan(mu))
proc initShoeRing*[T](length, width, pitch: T): ShoeRing[T]
func shoeXFromFront*[T](r: ShoeRing[T]; k: int): T          # phase + (k + 0.5) * pitch (shoe centre)
proc accumulateSlip*[T](r: var ShoeRing[T]; k: int; ux, uy, h: T)
proc advanceBelt*[T](r: var ShoeRing[T]; vBelt, h, entryUx, entryUy: T)  # exact sub-step entry correction, both directions
func shoeStress*[T](law: ShoeLaw[T]; p, jx, jy: T): tuple[tx, ty: T]  # tau_max(p)(1 - e^{-|j|/K}) along -j/|j|; 0 at j = 0
func shoeShearEnergy*[T](law: ShoeLaw[T]; p, j: T): T       # area * tau_max * (j - K(1 - e^{-j/K})) per unit area
func trapezoidPressure*[T](load, pitchMoment, length, width, x: T): T  # linear p(x), clamped >= 0 and renormalised to load
func janosiHanamotoTraction*[T](c, phi, K, W, A, s, L: T): T # closed form; s -> 0 Taylor branch
func bekkerTrackSinkage*[T](soil: SoilParams[T]; p, width: T): T
func bekkerTrackCompaction*[T](soil: SoilParams[T]; p, width: T): T   # b (kc/b + kphi) z^(n+1)/(n+1)
func highPassGuardZeta*[T](zeta, omega, h: T): T            # min(zeta, 0.5 / (omega h))
```
Widget tests: closed-form F(s) agreement (S84-1), entry-correction both directions, stress direction/zero handling, energy function derivative = stress (finite difference ≤ 1e−6 f64), trapezoid normalisation and clamping, Bekker round trip vs tire widget `bekkerSmallSinkage` where formulas coincide. `cartograph validate` must pass before `checkin`; if Nim packaging blocks checkin, record it and keep the build going with the cg/ install.

## 3. Engine module: `dynamics/tracked.nim` (types) + `dynamics/world_tracked.nim` (included like world_drivetrain) + `dynamics/snapshot_tracked.nim`
```nim
type
  TrackConfig*[T] = object
    side*: int8                     # +1 left, -1 right (y offset sign)
    roadWheels*: seq[Vec3[T]]       # hardpoints in chassis frame, front to back
    suspDirLocal*: Vec3[T]; restLength*, springK*, bumpDamp*, reboundDamp*, wheelRadius*: T
    patchLength*, width*, pitch*: T
    sprocketRadius*, beltInertia*: T   # belt DOF expressed at the sprocket
    maxTorque*, maxPower*, maxBrakeTorque*, servoGain*: T
    damperZeta*, damperTauF*: T       # defaults 0.5, 0.5 s
  TrackState*[T] = object
    ring*: ShoeRing[T]; hp*: HighPass[T]
    omega*, angle*: T               # sprocket speed and angle
    wheelComp*, wheelCompVel*, wheelLoad*: seq[T]; wheelContact*: seq[bool]
    normalLoad*, pitchMoment*, sinkage*, compactionForce*: T
    fx*, fy*, mz*: T                # last patch resultant in track frame (diagnostics)
  TrackedControls*[T] = object
    speedLeft*, speedRight*: T      # commanded belt speeds [m/s]
    brakeLeft*, brakeRight*: T      # [0, 1]
  TrackedLedger*[T] = object        # cumulative [J]; see section 5
  TrackedVehicle*[T] = object
    chassis*: BodyHandle; tracks*: array[2, TrackConfig[T]]; states*: array[2, TrackState[T]]
    controls*: TrackedControls[T]; soil*: ShoeLaw[T] + SoilParams[T]; ledger*: TrackedLedger[T]
  TrackedSystem*[T] = object
    vehicles*: seq[TrackedVehicle[T]]; time*: T
proc addTrackedVehicle*[T](w: var PhysicsWorld[T]; v: TrackedVehicle[T]): int32
proc makeCrawler*[T](w: var PhysicsWorld[T]; pos: Vec3[T]; mass, length, gauge, width: T; soil: SoilParams[T]): int32  # ready-made dozer/M113-sized preset
proc setTrackedControls*[T](w: var PhysicsWorld[T]; idx: int32; c: TrackedControls[T])
func trackedState*[T](w: PhysicsWorld[T]; idx: int32): TrackedReport[T]   # speeds, slips, loads, sinkage, ledger
```
`PhysicsWorld` gains `trackedSystem*: TrackedSystem[T]`; `stepTrackedSubstep(h)` is called right after `stepVehiclesSubstep(h)` at the same hook, only when active. Sleep/wake policy mirrors wheeled vehicles (wake on nonzero speed command or dynamic ground).

### Per-substep algorithm (per vehicle, per track)
1. **Suspension:** for each road wheel, `wheelRaycastNoAlloc` along suspDir, spring/damper force as in wheeled pass 1 (reuse the same formula; factor a shared inline helper rather than copying). Track normal load N = Σ wheel loads; pitch moment M = Σ load·x_wheel. Contact frame from the load-weighted average of hit normals and points; track x axis = chassis forward projected onto the contact plane.
2. **Pressure:** p(x) = trapezoidPressure(N, M, L, b, x). Sinkage z and compaction force R_c = bekkerTrackCompaction at the peak pressure; R_c acts against the track's ground-plane velocity with tanh(v / 0.05 m/s) regularisation.
3. **Slip at each shoe:** u_k = (belt surface velocity = −ω r along track x) − (hull point velocity at the shoe, projected onto the contact plane) + ground body point velocity if dynamic. Note sign convention: positive u_x means the track surface moves rearward relative to ground (driving).
4. **Damper:** high-pass force per track F_d = c_d (ū − u_f) applied at the patch centroid, with c_d = 2 ζ_eff √(k_T m_eff), k_T = Σ shoe tangent stiffness, m_eff = I_belt / r² combined with chassis mass per track (1/m_eff = r²/I + 2/m), ζ_eff = highPassGuardZeta(ζ, √(k_T m_eff)/m_eff, h); u_f updated with τ_F.
5. **Forces:** shoe stresses from current j (explicit, as probed) → per-shoe force on hull at the shoe world point, equal and opposite on a dynamic ground body. Sum fx·r → belt reaction.
6. **Belt DOF:** servo torque τ_m = clamp(servoGain·I·(ω_cmd − ω)/h-limited, ±maxTorque, |τ_m ω| ≤ maxPower); brake torque as Jolt (lock if it can stop the belt this substep); ω += h (τ_m − F_x r − τ_b)/I.
7. **Shoe update:** j_k += u_k(post-update velocities) h; advanceBelt(ω r, h, u at entry).
All buffers sized at `addTrackedVehicle`; zero steady allocations (S84-9).

## 4. Snapshot/hash
New `TRKV` chunk, present only when the tracked system is active; every field of TrackConfig/TrackState/controls/ledger written with the same fieldPairs codec and finite-bit checks as DRVT. `hashTrackedSystem` added beside `hashVehicleSystem` in the world hash. Old snapshots without TRKV restore unchanged.

## 5. Energy ledger (per vehicle, cumulative)
motorWork + brakeWork(≤0) + externalGravityWork = ΔKE_chassis + ΔKE_belts + ΔU_shear(Σ shoeShearEnergy) + exitDissipation(shear energy of shoes leaving the patch) + slipDissipation + damperDissipation + compactionWork + residual.
Slip dissipation is defined from the discrete stress–displacement path: Σ τ(j_old)·Δj − ΔU_shear per shoe (can be ≥ or < 0 per step; cumulative must stay ≥ −tolerance). Report residual relative to total energy transferred (Slice 82 normalisation). Tolerances below are set for the explicit scheme; planted-leak checks must fail them.

## 6. Gates (all f32 and f64; tolerances fixed now)
- **S84-1 widget traction:** steady F(s) vs closed form, s ∈ {0.01, 0.02, 0.05, 0.1, 0.2, 0.4, 0.9} × soils {drySand, sandyLoam, apolloLunar} × N ∈ {20, 40}: |rel| ≤ 5e−4 (probe: 5.3e−5).
- **S84-2 end-to-end drawbar:** crawler on flat sandyLoam heightfield pulling a horizontal spring to a static anchor; belt speed commanded so slip settles; mean pull over the last 5 s of 20 s within 3 % of 2·F_JH(s_measured) − 2·R_c.
- **S84-3 sinkage/compaction:** static settled sinkage vs Bekker z within 2 %; towed (belts free, brakes off) steady resistance vs 2·R_c within 3 % at 1 m/s.
- **S84-4 turning:** (a) braked spin of the chassis by an applied yaw torque on firm ground: resisting moment vs saturated Coulomb integral ∫ μ p |r| dA ≤ 1e−3 once saturated; (b) free pivot (speedLeft = −speedRight) for 20 s: steady yaw rate (last 10 s std/mean ≤ 2 %), net lateral patch force → |F_y| ≤ 2 % of W (pole shift, OQ-S84-6), sprocket torques within 3 % of the model's own quasi-static moment integral at the measured yaw rate. μWL/4 ratio recorded as information.
- **S84-5 static hold:** braked on 15° and 25° sandyLoam slopes: creep over 60 s after 2 s settle ≤ 1 mm; ledger shows no energy gain.
- **S84-6 ledger:** 60 s mixed drive/turn/brake run: |residual| ≤ 1e−3 (f64) and 5e−3 (f32) of energy transferred; planted leak (extra 1 % shoe force not booked) must exceed the tolerance.
- **S84-7 adversarial sweep:** mass {0.5, 11, 60} t × soils {apolloLunar, drySand, sandyLoam, firm μ 0.8} × commands {creep 0.2 m/s, 8 m/s full, pivot, brake from 8 m/s} × h {1/120, 1/240, 1/480}: no NaN/inf, |energy gain| none beyond ledger tolerance, coast ringing ≤ 5 flips after 0.5 s, pitch never exceeds 45° on flat ground.
- **S84-8 determinism:** serial = 1/4/8 workers bit-identical over 20 s; TRKV snapshot mid-run → restore → identical hash at the end.
- **S84-9 allocations:** new `tracked_vehicle` bench selector, row in `alloc_manifest.tsv` (class steady, ci 1, both precisions), 0/0 allocations per measured step; `test_slice83_allocs` style check in the new test file only if it stays within the suite budget.
- **S84-10 viability scene** (section 7), plus full `nimble test` (via `publish.sh run-locked`), `nimble bench`, verify_pkg green.

## 7. Proof-of-viability scene: `examples/dozer_worksite.nim`
20 t crawler dozer (patch 2.7 m, gauge 2.0 m, width 0.56 m, 6 road wheels per side) on a sandyLoam heightfield work site, 90 s, 21,600 steps at 240 Hz, f32 and f64, serial and 4 workers. Script: 0–10 s accelerate to 2.5 m/s; 10–20 s pivot 180°; 20–40 s climb a 20° ramp; 40–60 s push 24 rigid boxes (0.5 m, 150 kg) off the top; 60–70 s stop braked on the slope; 70–90 s reverse down. Report and gate: no NaN; max penetration of road-wheel rays/ boxes into the heightfield ≤ 2 cm; climb speed within 10 % of the quasi-static prediction from F_JH − R_c − W sin θ at the measured slip; braked creep ≤ 1 mm/s; ledger residual within S84-6 tolerance; serial = parallel hashes; 0 steady allocations. Print a per-phase table (speed, slip, sinkage, yaw rate, pitch, ledger terms). A 15 s shortened version (accelerate, pivot, climb start) becomes a regression test if it runs under 10 s per precision.

## 8. Build order and fallback (cycle 335)
1. Widget (create, implement, tests, example, validate, checkin) → 2. cg install + import → 3. types/system/hook + S84-1/3 → 4. S84-2/4/5 → 5. ledger S84-6 + sweep S84-7 → 6. snapshot/hash/determinism S84-8 → 7. bench + manifest S84-9 → 8. example scene → 9. full suite, bench, verify_pkg.
If the slice cannot finish green in one wake: commit the WIP on branch `slice84-wip` (not main), record status in the vault note, keep `main` green, and the next build wake finishes it before anything new.
