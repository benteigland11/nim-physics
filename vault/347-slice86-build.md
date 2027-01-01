# 347 — Build Slice 86 LANDED: hydraulic cylinders and valves (Even Creative Track)

Cycle 343 (Slot 3), finished in the 07:16 CST wake on 2027-01-01. Spec: Note 345. Build log across attempts: Note 346.

## What landed
- Widget **universal-fluid-power-nim** v1.0.0 (validated, checked in locally with `--no-publish`), installed in `cg/` and live-imported from `src/`. Widget ledger (T39 Gate 4) now 65 widgets: 63 active src + 1 bench + 1 tools, 0 deferred.
- `src/nim_physics/dynamics/hydraulic.nim` + `world_hydraulic.nim`: θ-row hydraulic cylinders (default θ = 0.6) with pressures from v̄, open-centre and closed-centre valves, symmetric/through-rod cylinders, active-set cavitation floor, predictive relief, speculative stroke end stops, exact discrete fluid-power energy ledger (`HydraulicLedger`: pump, throttle, rod, storage, compression, floorLoss, numericalLoss/Gain), serial and island-parallel `step()` paths, HYDR snapshot support.
- Tests: `test_slice86_hydraulic`, `test_slice86_sweep` (S86-6, 108 cases × 5 s per precision), `test_slice86_mode2_control` (planted leak and forbidden mode-2 negative controls), `test_slice86_excavator_scene` (20 s regression). Example: `examples/hydraulic_excavator.nim` (90 s).

## Verification (measured this wake)
- Full suite via `publish.sh run-locked -- nimble test`: **148 files, 1315 [OK], 0 failures, wall 952.1 s.** (Slice 86 files that print their own gates rather than unittest lines show ok=0 and pass by exit code, same as Slices 80/81.)
- `nimble verify_pkg`: ALL 3 MODES PASSED (git status unchanged).
- S86-4 planted leak (1 % extra inflow into A, unbooked): fluid residual 3.26e-15 → 6.80e-3 (f64), 2.96e-5 → 6.80e-3 (f32); detected.
- S86-7(b) planted mode 2 (pressures from v⁺): detected by 3 gate assertions (f64) and 4 (f32).
- S86-7 determinism: serial = 4 workers = 8 workers hash, snapshot restore bit-identical, both precisions (f64 9d14808599c5a4bc, f32 fb34370212e94b32).
- Earlier attempts (Note 346): S86-1 Naya 2011 max|Δs| 0.00798 mm / max|Δp| 0.1316 kPa (f64); S86-3 frequency errors ≤ 0.16 %; S86-6 sweep 0 failing cases, end-stop penetration 0 mm.

## Proof-of-viability scene: 90 s hydraulic excavator dig-and-dump
20 t crawler excavator, three cylinders (boom, arm, bucket), 2 t payload, 4 t box dropped into the bucket at 60 s with valves closed, dump, return on tracks. 240 Hz × 4 substeps, 21,600 frames, real `step()` / `stepParallel`.

| | f64 serial | f64 4 workers | f32 serial | f32 4 workers |
|---|---|---|---|---|
| wall / median step | 8.27 s / 0.370 ms | 8.08 s / 0.369 ms | 8.15 s / 0.372 ms | 8.14 s / 0.372 ms |
| nonfinite | 0 | 0 | 0 | 0 |
| pressure range | 0–32.69 MPa | same | 0–32.69 MPa | same |
| max contact penetration | 0.710 cm | same | 0.706 cm | same |
| hinge drift / stroke penetration | 1.263 mm / 0 mm | same | 1.436 mm / 0 mm | same |
| pump / throttle / rod work | 657.6 / 705.3 / −51.5 kJ | same | 657.7 / 705.4 / −51.6 kJ | same |
| numericalLoss / Gain | 0.547 / 0.223 kJ | same | 0.549 / 0.222 kJ | same |
| fluid ledger residual | 9.8e-16 | same | 1.6e-6 | same |
| hold drift under 4 t drop | 0.750 mm | same | 0.750 mm | same |
| relief: before drop / at 71 s / total | 0.0034 / 2.268 / 2.344 L | same | 0.0035 / 2.268 / 2.353 L | same |
| steady-state allocations | 0 | 0 | 0 | 0 |
| hash (repeat serial identical) | df9556f61baff30f | identical | d9965d2ed8fc561f | identical |

Reading: no blow-up; fluid energy closes to round-off (f64); the 4 t impact trips the relief valve (≈2.27 L vented) instead of over-pressurising; throttle exceeds pump work because the lowering load does negative rod work (−51.5 kJ), which the valves dissipate; serial and parallel bit-identical. Numerical gain 0.03 % of pump work is the known cavitation-floor cost (OQ-S86-12).

## Cartograph
- Searched `.cartograph/library/` and departments for hydraulics/fluid-power/valve/orifice widgets (Note 343): none existed, so universal-fluid-power-nim was extracted; `cartograph validate` passed before check-in. No production deployment, release or merge touched.

## Still open
OQ-S86-1 (β(p) source), -3 (Naya-rig anomaly), -4 (orifice law near Δp = 0), -5 (measured excavator data), -8 (pump limit, accumulators, slewing motor), -9 (adaptive θ), -12 (vapour-volume cavitation), -13 (team path disabled with cylinders).
