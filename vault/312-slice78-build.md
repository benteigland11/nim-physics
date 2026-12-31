# Note 312 — Build Slice 78 AS BUILT: thermal rigid bodies (Cycle 311, Slot 3, Even Creative Track)

Started by the 17:16 CST wake on 2026-12-30, which was interrupted before its full-suite run finished. The 18:48 CST wake finished and verified it. Spec: Note 311. Research and probes: Notes 309, 310.

## Built
- **Widget `universal-thermal-network-nim`** (`cg/universal_thermal_network_nim/`): implicit backward-Euler thermal network with deterministic conjugate-gradient conduction, convection, radiation and `lumpedCooling`. `src/nim_physics/dynamics/thermal.nim` imports and re-exports it, so there is no duplicate copy in `src/`.
- **Engine:** `thermal.nim` (types, ledger, eligibility), `world_thermal.nim` (public API: `setThermal`, `setThermalEnvironment`, `temperature`, `heatCapacityOf`, `thermalEnergy`, `thermalLedger`), `snapshot_thermal.nim` (THRM snapshot section), plus hooks in `world.nim`, `snapshot.nim` and `nim_physics.nim`.
- **Tests:** `tests/test_slice78_thermal.nim` and `tests/slice78_gates.nim` (S78-1..10 through `w.step`, `stepParallel` and `tryStep`, f32 and f64). `test_slice69_test_budget` T69-0 tracked-config count changed 83 → 84 because Slice 78 adds one `.nims` config. This updates the inventory only and loosens no check.
- **Example:** `examples/thermal_brake.nim`. **Bench:** `benchmarks/bench_thermal.nim`.

## Verified (measured on this box, 2026-12-30)
- Full suite: `publish.sh run-locked -- nimble test --resume`: **122 files, 1236 OK, 0 failures** (runner wall 615.8 s for the resumed run). The first resumed run failed only T69-0 (count 84 vs 83); fixed as above.
- `nimble verify_pkg`: all 3 modes passed, git status unchanged.
- `cartograph validate` on the widget: valid, with one warning (hard-coded Stefan–Boltzmann constant).
- Gates (f64 / f32):
  - S78-1 cooling max rel err: 4.810e-4 / 4.811e-4 at dt 1/60; 4.815e-5 / 4.827e-5 at dt 1/600; ratio 9.99 / 9.97 (first order).
  - S78-2 equilibrium rel err: Al-Cu 2.48e-10 / 1.00e-8; Al-PTFE 3.31e-10 / 1.36e-8. No overshoot. Resting-contact dissipation 1.12e-3 J (f64) is included.
  - S78-3 brake (v0 ∈ {0.5, 3, 10}, μ ∈ {0.2, 0.8}): worst |heat/(½mv0²) − 1| = 1.42e-5 (f64, v0 0.5, μ 0.8) / 1.19e-5 (f32). |ledger − ΔE_mech| ≤ 9.9e-16.
  - S78-4 bounce: booked heat = −ΔE_mech to 9.1e-17 (f64) / 5.4e-8 (f32). Ratio to (1−e²)KE_pre is 1.05–1.34 (reported, not gated).
  - S78-5 50-body pile: ledger rel 2.6e-15 / 4.2e-16, unaccounted 0, CG converged.
  - S78-6 jointed component: flagged ineligible for 90 steps, unaccounted 4.4534 J reported, bob temperature unchanged.
  - S78-7 radiation rel err: 3.42e-4 at dt 1/60, 1.71e-4 at dt 1/120, order 1.01 (both precisions).
  - S78-8 stiff sweep (mass 1:1000, k 1:10⁴, dt 1/60 and 1/1000): heat drift ≤ 1.1e-14, CG 2–4 iterations. Max temperature exceeds the initial 1000 K by ≤ 9.2e-3 K because contact dissipation is a heat source in this scene.
  - S78-9: serial, parallel(1), parallel(4) and tryStep hashes are bit-identical. Snapshot round trip is bit-exact over 60 steps.
  - S78-10: hash with thermal cleared equals the plain hash; steady-state allocations 0 with thermal on and 0 with it off.
- Example `thermal_brake`: friction heat 100.000 J vs ½mv² = 100 J, PASS.
- Bench (1000-box pile, f64, serial, `-d:danger`): median 34.8 ms/step with thermal off, 35.9 ms/step with thermal on (+3 %).

## Deviations and open questions
- **OQ-S78-8:** the S78-9 spec asks for 1, 4 and 8 workers. The test checks 1 and 4 only. Add 8 workers.
- **OQ-S78-9:** `cartograph checkin --no-publish` paused on a contamination warning (hard-coded Stefan–Boltzmann constant). It was not overridden, so the widget is not checked in. Either justify the physical constant through `--override-reason` in a reviewed wake, or make it a parameter with a default.
- Ledger "gain" in S78-5 (1.73 f64 / 1.40 f32) and the `noImpulse` term are reported but have no gate yet; review alongside OQ-S78-7.

## Cartograph
Searched for thermal and sparse-CG widgets in Notes 309–311. None fit, so universal-thermal-network-nim was created. It is used from `src/`, validated, and its checkin is paused (OQ-S78-9). Nothing was published or deployed.
