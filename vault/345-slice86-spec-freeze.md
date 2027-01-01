# Note 345 — Cycle 342 (Slot 2): Slice 86 SPEC FROZEN — fluid-power hydraulic cylinders (Even Creative Track)

**SPEC FROZEN.** This builds on Notes 343 (research, Naya benchmark) and 344 (θ-row probes). The build is Cycle 343.

## 0. Engine-consistency probe (measured this wake)
Probe: `vault/prototypes/cycle342_hydraulic_engine_consistency.nim`. The engine's TGS substep moves positions with the final velocity (x += h v⁺), whereas the Note 344 prototype moved them with v̄. I tested three modes with θ = 0.5 on the same rigs:
- **Mode 0** (prototype, x with v̄): abrupt reversal at 240 Hz gives 3.06 / 4.41 / 4.97 mm (2 / 20 / 60 t). Ledger 5.71e-4.
- **Mode 1** (engine x with v⁺, pressures from v̄ = θv⁺ + (1−θ)v_n):
  - Abrupt reversal: 3.86 / 4.77 / 5.31 mm at 240 Hz and 0.61 / 1.40 / 1.18 mm at 960 Hz.
  - Ledger 8.58e-4 at 240 Hz and 4.17e-4 at 960 Hz.
  - Steady speed exact (≤ 1.6e-14). Frequency identical to mode 0.
  - Stable at 60 Hz.
- **Mode 2** (engine x with v⁺, pressures from v⁺): **unstable at 60 Hz**. The locked-valve amplitude grows 3463×, and the ledger residual is 232 × pump work. At 240 Hz it is 2–4× less accurate (5.7–22 mm) with a ledger of 9.6e-3.

**Decision: mode 1.** Pressures must be recovered from v̄, the θ-weighted axial relative velocity, using the row velocity at substep start (v_n, stored in prepare). Using v⁺ alone is forbidden, and test S86-7b plants it to prove the gate catches it.

## 1. Module layout
- **Widget (new, Cartograph): `universal-fluid-power-nim` 1.0.0.** Pure scalar code with no engine types:
  - `orificeFlow(cd, area, rho, dp, pLam)` and its derivative. This is the regularized sqrt law; the Borutzky 2002 form is deferred (OQ-S86-4), and the pLam default is 1e4 Pa, documented.
  - `valve43Areas(u, aMax, overlap, leakArea)`.
  - `chamberCoeffs(theta, h, beta, V, q, g, area) -> (e, k)`.
  - `rowCoeffs(theta, h, ...) -> (f0, ceff)`.
  - `recoverPressures`, with an active-set cavitation floor (≤ 3 passes).
  - `reliefFlow(p, pCrack, pFull, aRelief)`.
  - `storageEnergy(V, p, beta)`.

  Tests must reproduce the Note 344 P3 closed form (≤ 1e-12 on the scalar solve) and P4 frequency, plus an example. Run `cartograph validate`, then `checkin` only when it is green. Then install it into `cg/` and import it from `src/`.
- **`src/nim_physics/dynamics/hydraulic.nim`:** types and the per-cylinder math wrapper.
- **`world_hydraulic.nim`:** world API, solver hooks and ledger.
- **`snapshot_hydraulic.nim`:** the HYDR chunk.
- Re-export from `nim_physics.nim`.

## 2. Types and API
```nim
type
  HydraulicCylinderDef*[T] = object
    bodyA*, bodyB*: BodyHandle          # cylinder barrel / rod ends (either may be static)
    anchorA*, anchorB*: Vec3[T]         # local pin points; axis = anchorB - anchorA (jkDistance-style, refreshed per substep)
    boreArea*, rodSideArea*: T          # A_A (cap side), A_B (annulus), A_B < A_A allowed
    closedLength*, stroke*: T           # pin-to-pin length at full retraction; stroke length
    deadVolumeA*, deadVolumeB*: T       # hose + port volumes (> 0 required)
    bulkModulus*: T                     # effective beta (default 1.2e9 Pa)
    viscousFriction*: T                 # N s/m
    theta*: T                           # 0.5 default, [0.5, 1]
    initialPressureA*, initialPressureB*: T
  HydraulicSupply*[T] = object          # one per circuit
    pumpPressure*, tankPressure*: T     # fixed-pressure source first (pump flow limit deferred)
    reliefCrack*, reliefFull*: T        # relief on each chamber, 0 = off
    reliefArea*: T
    rho*, cd*, vapourPressure*: T
  ValveDef*[T] = object
    maxArea*, overlap*, leakArea*: T    # 4/3 proportional valve, u in [-1, 1]
  HydraulicHandle* = distinct int32

proc addHydraulicCylinder*[T](w: var PhysicsWorld[T]; cyl: HydraulicCylinderDef[T];
                              valve: ValveDef[T]; supply: HydraulicSupply[T]): HydraulicHandle
proc removeHydraulicCylinder*[T](w: var PhysicsWorld[T]; h: HydraulicHandle): bool
proc setValveCommand*[T](w: var PhysicsWorld[T]; h: HydraulicHandle; u: T)         # clamped to [-1, 1]
func hydraulicState*[T](w: PhysicsWorld[T]; h: HydraulicHandle): HydraulicReport[T]
  # pressureA/B, length, extension, velocity, force, flows qPA/qAT/qPB/qBT/relief, cavitatingA/B
func hydraulicLedger*[T](w: PhysicsWorld[T]): HydraulicLedger[T]
  # pumpWork, throttleLoss, reliefLoss, fluidStorage, sealLoss, mechanicalWork, numericalLoss
proc equilibriumPressures*[T](w: PhysicsWorld[T]; h: HydraulicHandle; load: T): tuple[pA, pB, u: T]  # helper for static starts
```
Invalid definitions raise ValueError: non-positive areas, rodSideArea ≥ boreArea, deadVolume ≤ 0, beta ≤ 0, theta outside [0.5, 1], or non-finite values.

## 3. Solver integration (mirror the tendon hooks in world.nim, serial and island-parallel paths)
- **hyPrepareAll(h), per substep:**
  - Refresh anchors and axis u, and the length L. Extension is s = L − closedLength.
  - Volumes: V_A = A_A s + V0_A, V_B = A_B (stroke − s) + V0_B.
  - Compute the flows q and conductances g at the current pressures and valve command (valve, pump, tank, relief).
  - Compute (e, k) per chamber. Store v_n as the axial relative velocity at substep start.
  - Row: λ_target = h(F0' − c' v⁺), with F0' = F_n + θΣAe + θ(1−θ)K v_n + θc v_n and c' = −θ²K + θc (Note 344 derivation).
  - The effective mass is the same as jkDistance.
- **hyWarmAll:** no warm start. The row is a force law, not a constraint: λ starts at 0 each substep.
- **hySolveAll (each TGS iteration):** dλ = (h(F0' − c' vn) − λ)/(1 + h c' k_inv), applied along u, where vn is the current axial relative velocity. It is solved in both the biased and relax passes with the same law (no position bias).
- **hyCommitAll (after the relax pass):**
  - v⁺ = final vn, and v̄ = θv⁺ + (1−θ)v_n.
  - p = p + e + k v̄, with the active-set floor at vapour pressure.
  - Accumulate ledger terms at θ-weighted pressures.
  - End of stroke: if s leaves [0, stroke], a speculative limit row, like the prismatic limit, stops the rod. Its work is booked as `mechanicalWork` into the end stop, and the event is recorded.
- Islands: a cylinder joins its two bodies into one island, like a joint. Sleeping is allowed only if u = 0 and |ṗ| is below a threshold. Otherwise keep the island awake.
- Determinism: ordering is by handle, and the serial and parallel results must be bit-identical.

## 4. Gates (f64 and f32, through `PhysicsWorld.step` / `stepParallel`)
- **S86-1, Naya 2011 benchmark in 3D** (Note 343 parameters):
  - Setup: a 200 kg rod and a 250 kg tip mass as one body, hinged to static ground at A, with a cylinder from the rod midpoint to B. β = 1.2e9, V0 = 1e-9 (as near zero as allowed), c = 1e5, spool schedule ±0.01.
  - The reference is an independent in-test RK4 at h = 1e-6 of the reduced θ model (port `cycle340_hydraulic_cylinder_probe.nim`; no engine calls).
  - At 240 Hz × 4 substeps, f64, outside 20 ms switch windows: |Δs| ≤ 0.1 mm and |Δp| ≤ 10 kPa. f32: |Δs| ≤ 0.5 mm and |Δp| ≤ 50 kPa.
  - The equilibrium start must hold |ds| ≤ 1e-6 m over the first 2 s.
- **S86-2, steady speed** for u = 1 with loads 0 / 50 / 150 kN (Note 344 rig: horizontal sled on a prismatic joint plus a cylinder): |v − v_cf|/v_cf ≤ 1e-6 f64 and ≤ 1e-4 f32.
- **S86-3, locked-valve frequency** for (β, m) ∈ {(1.2e9, 2 t), (0.3e9, 20 t), (1.8e9, 0.5 t)}. Use a substep count such that ωh ≤ 0.3. Gate: frequency within 0.5 %. Measure the peak envelope over 2 s, where the θ = 0.5 envelope must retain ≥ 0.9 of its initial amplitude and θ = 1 must decay monotonically.
- **S86-4, ledger closure**, u = 0.3 profile, 5 s:
  - θ = 0.5 at 240 Hz: |residual|/pumpWork ≤ 1e-3 with numericalLoss = 0 booked. Also report θ = 1.
  - Planted leak (1 % extra flow into A, not booked) must be caught with residual > 5e-3.
- **S86-5, cavitation and relief:**
  - Abrupt full valve reversal (Note 344 P1, 20 t): pressures ≥ vapour, no NaN, max |Δx| vs the in-test reference ≤ 6 mm at 240 Hz.
  - Relief: a load drop onto a closed valve raises p_A to crack pressure, and relief flow is > 0 and bounded by p ≤ reliefFull + 5 %.
- **S86-6, adversarial sweep:** β {0.2, 1.2, 1.8}e9 × mass {0.2, 2, 20} t × valve step amplitude {0.1, 1.0} × rate {60, 240, 960} Hz × θ {0.5, 1}, 5 s each. Gates:
  - finite values, pressures ≥ vapour, ledger ≤ 2e-2 at 60 Hz and ≤ 2e-3 at ≥ 240 Hz (numericalLoss booked);
  - no end-stop penetration > 1 mm;
  - no energy gain (the total bookable energy must not rise above pump work by more than the ledger tolerance).
- **S86-7, determinism and snapshots:**
  - Serial = 4 = 8 workers, bit-identical.
  - The HYDR snapshot round-trips mid-motion, bit-identical afterwards.
  - Old snapshots without HYDR still restore.
  - (b) Planted mode-2 pressure recovery (from v⁺) must fail S86-1 or S86-3.
- **S86-8, full suite:** green, with the budget kept in warn mode (OQ-S85-3). `verify_pkg` green.

## 5. Proof of viability — hydraulic excavator dig-and-dump cycle (S86-9)
`examples/hydraulic_excavator.nim` with regression test `tests/test_slice86_excavator_scene.nim` (first 20 s).
- **Machine:** the Slice 84 crawler base, 20 t, on firm soil. It carries a house body welded to the chassis; slewing is deferred. Boom, arm and bucket are hinged links of 1.8 t, 0.9 t and 0.6 t, each driven by one cylinder on one supply: pump 30 MPa, tank 0.3 MPa, relief at 32 to 34 MPa.
- **Script (90 s at 240 Hz × 4 substeps, f32/f64, serial and 4 workers):** raise the boom, curl a 2 t payload box into the bucket (a rigid box resting in the bucket, with contacts), swing by driving the tracks in a pivot turn, dump, and return. At 60 s the valve closes while a 4 t box drops into the bucket from 0.5 m, which must trip the relief.
- **Must show:**
  - no NaN, pressures in [p_vap, reliefFull × 1.05];
  - the ledger closes ≤ 2e-3 of pump work;
  - boom-hold drift with the valve closed ≤ 5 mm over 10 s (only dead-volume compressibility, no leak);
  - cylinder forces consistent with static moment balance at three held poses, within 2 %;
  - payload box penetration ≤ 1 cm;
  - 0 allocations inside step() after warm-up;
  - identical hashes for serial and 4 workers and for repeated runs;
  - recorded wall time.

## 6. Build order (Cycle 343)
1. Widget: create, validate and check in `universal-fluid-power-nim`, then install into `cg/`.
2. hydraulic.nim and world_hydraulic.nim hooks (serial first, then the island path).
3. S86-1..5 tests.
4. HYDR snapshot and S86-7.
5. S86-6 sweep.
6. Viability example and scene test.
7. Shard entries if the new files exceed 60 s (`nimble test --update-shards` for existing entries; update T69-1 consistently with the LPT plan).
8. Full suite through run-locked, verify_pkg, and vault note 346.

Fallbacks: if the island-parallel path is not bit-identical, ship serial-only with stepParallel falling back and an OQ logged; do not loosen S86-7. If the S86-1 f64 tolerance fails, report the measured error and find the cause (reference port vs engine) before touching the gate.

## Cartograph
- Searched again: no fluid-power or hydraulics widget, and no physics department.
- Reuse: `universal-track-terramechanics-nim` (crawler base in the scene), the existing joint code (hinges), and `universal-bench-stats-nim` for scene statistics.
- New: `universal-fluid-power-nim` (above).
