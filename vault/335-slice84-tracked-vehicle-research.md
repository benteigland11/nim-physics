# 335 — Slice 84 Research: Tracked Vehicles with Lagrangian Track-Shoe Shear Memory (Cycle 332, Slot 0, Even Creative Track)

**Date:** 2026-12-31 (~19:30 EST). **Track:** Build Slice 84 is even → Creative Physics Exploration.
**Question selected:** tracked (skid-steer) vehicles on deformable and firm ground, a natural creative follow-on to the wheeled stack that is now complete (tire widget 1.1.1 with Bekker–Wong–Reece soils, drivetrain widget 1.0.2, convoy/hill-climb scenes). Bulldozers, excavators, tanks, agricultural crawlers and tracked robots are common in games and engineering; the engine has no way to simulate them today (`grep -ril "tracked\|track link" src` only hits an unrelated variable-mass comment).

## 1. Reference designs surveyed

### 1.1 Jolt Physics `TrackedVehicleController` (read from source, master, 2026-12-31)
Source: `Jolt/Physics/Vehicle/TrackedVehicleController.cpp` and `VehicleTrack.h` (raw GitHub, fetched this cycle).
- Each track is **one angular DOF** on the driven wheel (`mAngularVelocity`, `mInertia`, `mAngularDamping`, `mMaxBrakeTorque`, `mDifferentialRatio`); all road wheels of the track share it.
- Engine RPM is set from the fastest track; transmission torque is split by left/right ratio inputs and applied to the track DOF, with a 0.1 % slop clamp on max angular velocity. `SyncLeftRightTracks()` enforces the commanded left/right ratio.
- Ground interaction: per road wheel, a **Coulomb** longitudinal impulse clamped to `combinedLongitudinalFriction × suspensionLambda`, aimed at zeroing track/ground slip in one step; the track DOF receives the reaction. Lateral friction per wheel is also Coulomb.
- Consequence: no slip-dependent traction (no Janosi–Hanamoto curve), no soil sinkage/compaction resistance, and skid-steer turning resistance comes only from per-wheel Coulomb lateral friction at wheel points, not a distributed patch. Good game behaviour, but it cannot reproduce drawbar pull vs slip or soil-dependent turning.

### 1.2 Terramechanics theory (derived here; sources cited for the models, not for equation numbers)
- **Shear stress–displacement (Janosi & Hanamoto 1961):** τ = τ_max (1 − e^{−j/K}), τ_max = c + p tan φ. The tire widget already stores c, φ and K (`kShear`) per soil (sandy loam c = 1720 Pa, φ = 29°, K = 0.025 m).
- **Shear displacement along a track under uniform slip:** a shoe entering the patch at the front accumulates j(x) = s·x where s = 1 − V/(r ω) (Wong's slip definition). Integrating τ over a patch of width b and length L with uniform pressure gives the closed form (derived this cycle):
  **F(s) = (A c + W tan φ) [1 − K/(sL) (1 − e^{−sL/K})]**, A = bL. This is the S84 traction reference.
- **Bekker sinkage and compaction resistance (uniform pressure p = W/A):** z₀ = (p / (k_c/b + k_φ))^{1/n}; compaction resistance per track R_c = b (k_c/b + k_φ) z₀^{n+1}/(n+1) (the work of pressing a b-wide rut of depth z₀ per unit travel; derived by integrating the Bekker pressure–sinkage law). Reuse `bekkerSmallSinkage`/`SoilParams` from `universal-vehicle-tire3d-nim` 1.1.1.
- **Skid steering (Steeds 1950; Kitano & Jyozaki 1976; Wong & Chiang 2001, Proc. IMechE D 215):** Wong & Chiang's general theory computes the turning resistance from the same shear stress–displacement relation, with a shear-displacement *vector* per track point, instead of a fixed lateral friction coefficient. For a pivot turn on firm ground with uniform pressure and a saturated Coulomb lateral stress μ_t p, the moment of turning resistance is (derived): **M_r = μ_t W L / 4** (two tracks). Confirmed via the 2024 review in *Discover Applied Sciences* (doi 10.1007/s42452-024-06039-1) that Steeds, Kitano–Jyozaki and Wong–Chiang are the standard lineage; it did not restate formulas, so the forms above are my derivations and the build gates check them numerically.
- Chrono::Vehicle (SBEL TR-2016-08, found but not read this cycle) models tracks as chains of individual shoe bodies (M113 benchmark); far too heavy for a general engine loop. Recorded as the external-validation reference for a later hardening slice (OQ-S84-5).

## 2. Proposed design: Lagrangian track-shoe shear memory
Middle ground between Jolt (one DOF, Coulomb per wheel) and Chrono (rigid shoe bodies):
- Per track: one **belt-speed DOF** (like Jolt) plus a ring of **N discrete shoe stations** on the ground patch. Shoes are kinematic; each carries a 2D shear displacement j_k = (j_x, j_y) in the track frame.
- Each substep: slip velocity at shoe k, v_s,k = (belt velocity at the shoe) − (ground-contact point velocity of the hull at the shoe), projected into the track frame; j_k += v_s,k h. Belt phase advances by v_b h; a shoe that leaves one end re-enters the other. This is the exact Lagrangian solution of ∂j/∂t + v_b ∂j/∂x = v_s, with no numerical diffusion, and discrete shoes are physically real (pitch ≈ 0.15 m on an M113-sized track).
- Stress: τ_k = τ_max(p_k) (1 − e^{−|j_k|/K}) along −ĵ_k (Wong–Chiang direction rule); force per shoe b·pitch·τ_k applied at the shoe point on the hull (gives both traction and skid-steer yaw resistance from one law), reaction on the belt DOF via the sprocket radius.
- Pressure p_k: uniform W_track/A by default, or road-wheel-peaked option later (OQ-S84-3). Normal support from the existing suspension/raycast path per road wheel; shoes take p from the nearest road-wheel load (spec detail for Slot 2).
- Zero speed works naturally (j grows uniformly like a LuGre bristle → static hold on slopes). Reversing handled by re-entry at the rear.

## 3. Prototype (vault/prototypes/cycle332_track_shoe_proto*.nim) — measured this cycle
Single track, sandy loam (c 1720 Pa, φ 29°, K 0.025 m), L 2.67 m, b 0.38 m, W 54 kN (half of ~11 t), v_b 5 m/s, h 1/240 s, force time-averaged over 3–6 s.

| Variant | N shoes | worst rel. error vs F(s) closed form, s ∈ {0.02…0.8} |
|---|---|---|
| naive entry (new shoe j = 0) | 20 / 40 / 80 | −5.9e−3 (bias independent of N) |
| **sub-step entry correction** j_entry = v_s · x_entry / v_b | 40 | **5.28e−5 (f64), 5.30e−5 (f32)** |
| same | 80 | 5.28e−5 (f64), 5.37e−5 (f32) |

Finding 1: the naive scheme has a constant ≈ −0.5 % bias from shoes re-entering with j = 0 while already up to v_b h past the front edge. Initialising j with the exact sub-step entry time removes it (≈ 110× smaller error). The remaining 5e−5 does not shrink with N, so it is time-step/averaging error; the gate tolerance below allows 5e−4.

Finding 2 (dynamic 1-DOF launch, no soil damping): after drive torque is removed, the belt/hull shear spring (k₀ = τ_max A/K ≈ 2.4 MN/m per track here) rings: 54 acceleration sign flips in 9 s coast in f64; 12 with Kelvin–Voigt shear damping ζ = 0.3; 0 with ζ = 1. The spec needs soil shear damping (or an implicit belt/shear solve) — OQ-S84-1.
Finding 3: in that f32 run at V ≈ 32 m/s, coast-phase velocity increments fell below float32 resolution (0 flips, not because it was damped). The launch ledger also left shear-spring energy untracked (2·work_in − KE = 118 kJ at ζ = 0). Both must be handled in the build's ledger (OQ-S84-2). The test scene also lacked rolling resistance, so its 32 m/s is not physical; the real scene adds compaction resistance.

## 4. Cartograph search (this cycle)
- `.cartograph/library/universal` has 62 widgets; grep of all `widget.json` for track|terramech|janosi|skid|bekker|shear displacement hits only tire3d (Bekker–Wong–Reece wheel), acoustic-probe, PBF fluid and contact-manifold (unrelated word hits). **No track/skid-steer widget exists.**
- Departments: only `woodworking` — no vehicle or physics department.
- **Reuse:** `universal-vehicle-tire3d-nim` 1.1.1 (`SoilParams`, soil presets, `bekkerSmallSinkage`), `universal-drivetrain-nim` 1.0.2 (engine DOF, gearbox, clutch; each track becomes a driveline output with a steering brake/clutch).
- **Extract (build):** NEW `universal-track-terramechanics-nim` 1.0.0 — shoe ring, entry-corrected advection, Janosi–Hanamoto 2D stress, closed-form F(s) and Bekker R_c helpers, pure and allocation-free.

## 5. Draft gates S84 (to be frozen in Slot 2), all in f32 and f64
- **S84-1 traction curve:** widget steady F(s) vs closed form, s ∈ {0.01…0.9} × 3 soils × N ∈ {20, 40}: |rel| ≤ 5e−4.
- **S84-2 end-to-end drawbar pull:** tracked vehicle in the real world `step()` pulling a spring-anchored load at fixed slip on sandy loam; measured pull within 3 % of F(s) − R_c.
- **S84-3 sinkage/compaction:** static sinkage vs Bekker z₀ within 2 %; towed-resistance force vs R_c within 3 %.
- **S84-4 pivot turn on firm ground:** counter-rotating tracks, saturated lateral stress; measured yaw-resisting moment vs μ_t W L/4 within 3 %.
- **S84-5 static hold:** braked on 15° and 25° slopes (below φ); creep after settling ≤ 1 mm over 60 s; no drift-energy gain.
- **S84-6 energy ledger:** engine work = ΔKE + ΔPE + compaction work + shear slip dissipation + stored shear energy + damping, closed to ≤ 1e−6 relative (f64) / 1e−3 (f32) over 60 s.
- **S84-7 adversarial sweep:** mass 0.5–60 t × slip/turn commands × soils (lunar, dry sand, sandy loam, firm) × h ∈ {1/120, 1/240, 1/480}: no NaN, no energy gain, bounded ringing.
- **S84-8 determinism:** serial = 1/4/8 workers bit-identical; snapshot/restore round-trip bit-identical.
- **S84-9 zero steady allocations** in the strict `bench_allocs` gate (Slice 83) for a new `tracked_vehicle` selector.

## 6. Draft proof-of-viability scene (Ben, 2026-12-31 culture rule)
**"Dozer on a work site", 90 s simulated, 21,600 steps at 240 Hz, f32 and f64, serial and 4-worker:** an ~20 t crawler dozer on sandy loam accelerates, makes a pivot turn, climbs a 20° ramp (heightfield), pushes a pile of rigid boxes (compound contacts), stops braked on the slope, then reverses down. Must show: no NaN, no tunnelling into the heightfield, climb speed and slip consistent with F(s) − R_c − W sin θ, turn rate sensible vs the pivot-moment prediction, energy ledger closed, bit-identical reruns, zero steady allocations. Keep as `examples/dozer_worksite.nim`, with a shortened regression version if cheap.

## 7. Next (cycle 333, Slot 1)
Probe OQ-S84-1 (damping vs implicit belt–shear solve: stability at h = 1/60…1/480, ringing, drawbar accuracy) and OQ-S84-3 (pressure distribution from road-wheel loads), and prototype the 2D shear vector in a pivot turn against μ_t W L/4.
