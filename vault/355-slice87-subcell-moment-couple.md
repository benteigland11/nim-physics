# 355 — Slice 87 build: second-order sub-cell moment couple; S85-2 and 190 s scene green (Cycle 347, Slot 3) — full suite pending

Date: 2027-01-01, 13:18 ET wake. Amends the frozen method (Note 350 §3) after the cell-convergence study in Note 354. No gate tolerance is changed.

## Method
- **Sub-cell lateral-stress moment.** Each fixed cell applies its mean stress at the cell centre. A linear profile inside the cell, with an MC-limited slope s of the lateral cell stress σy taken from neighbouring cells, carries an extra moment area·s·dx/12. Ghost cells: σy = 0 at the entry face (fresh ground); at the exit face the edge value is extended, which gives zero slope. The per-cell couples are summed, and each track applies **one couple** Fc = area·Σs/12: forces ±ey·Fc at the contact centre ± ex·dx/2, on the chassis and, through addTrackedReaction, on the centre wheel's ground body (the same attribution as the shear damper). mz and mzLateral include Fc·dx.
- **Ledger.** The couple's work over the same mid-step slip is booked as slip dissipation: −Fc·(u_y(+) − u_y(−))·h, using trackedSlipAt at the two couple points with midV/midA. The dynamic-ground correction includes both couple forces.
- **Performance.** The midpoint stress from Note 353 is now computed directly as tm·z_mid, with tan φ cached per track and no ln/exp round trip through plasticShearStep and shoeStress. The couple costs 2 slip evaluations per track per step.
- New scratch field: `TrackedYawControl.subcellCouple[2]`. It is not hashed and not persisted.

## Accuracy (probe_s852, f64, mu 0.8; engine minus bristle reference, units of 1e-3)

| K | belt | legacy | Note 353 only | + couple, 1 substep | 2 substeps | 4 substeps | converged n→80 (Note 354) |
|---|---:|---:|---:|---:|---:|---:|---:|
| 0.005 | 0.3 | −2.41 | −2.93 | −1.77 | −1.77 | −1.78 | −2.25 |
| 0.005 | 1.2 | −2.24 | −3.04 | −1.88 | −2.00 | −2.03 | −2.35 |
| 0.025 | 0.3 | −1.74 | −1.86 | −0.87 | −0.88 | −0.88 | −1.02 |
| 0.025 | 1.2 | −1.20 | −1.81 | −0.82 | −0.86 | −0.88 | −1.00 |

Ledger relative residual ≤ 4.2e-16 in all cases. The correction slightly overshoots the n → ∞ value (by 0.1–0.5e-3), because the real profile inside a cell is not linear. It removes 85–160 % of the spatial excess and leaves every case well inside the gate. test_slice85_turning S85-2 worst dBr: **2.269e-3 (f64) / 2.274e-3 (f32)**, gate 3e-3 (it was 5.204e-3 at the start of this build and 3.436e-3 after Note 353). S85-4 bristle gap 0.0783 (legacy 0.0785).

## Targeted tests (run-locked, before the performance rewrite, same arithmetic except the aggregation)
15/15 PASS: slice84 tracked / dozer scene, slice85 turning / sweep / excavator scene, slice86 hydraulic / sweep / mode2 / excavator scene, slice87 kernels / lowspeed_yaw (58) / sweep (32) / determinism (18) / scene (2), slice83 allocs (20).

## Proof-of-viability: full 190 s crawler precision-positioning matrix (examples/crawler_precision_positioning.nim, re-run after all changes, exit 0)
45,600 steps at 240 Hz. Serial, rerun, 4 workers, 8 workers, restored at 80 s and allocation-instrumented runs, in f32 and f64. Every continuous run passes.
- Hashes are identical across all runs: f64 14423473471936702362, f32 9035593867023453078. Allocations after 1 s: 0 (both precisions).
- Crawler A (30 t), f64: window yaw 0.054349 / −0.054349 / 0.027211 rad/s, CV ≤ 3.4e-14. Error vs bristle reference: yaw 0.21 / 0.21 / 0.10 %, lateral moment 0.28 / 0.28 / 0.06 %. Vs Wong–Chiang: 0.44 / 0.44 / 0.32 %. Heading at 98 s: 0.00275 rad.
- Crawler B (11 t, moving platform), f64: yaw 0.069178 / −0.069178 / 0.034570; lateral-moment error vs Wong–Chiang 0.75 / 0.75 / 0.89 %.
- Box penetration: ground 1.14 mm, chassis 0.99 mm (f64) / 0.46 mm (f32). Box displacement 1.39–1.40 m. Minimum support clearance 3.86 m. Hold speed ≤ 1.9e-7 m/s.
- Max ledger gate ratio: 3.6e-5 (f64), 5.1e-3 (f32).
- **Serial step time vs legacy: 1.083× (f64, 0.0534 vs 0.0493 ms) and 1.135× (f32, 0.0427 vs 0.0376 ms).** Gate ≤ 1.25. The unoptimized first version of the couple measured 1.296× / 1.414× and failed; the rewrite above fixed it.

## Cartograph
No new widget. The couple and the midpoint stress use engine state (wheel ground bodies, ledger), and the generic slope kernel already exists in universal-track-terramechanics-nim 1.1.0 (`mcSlope`), which is reused here. No deployment, release or merge.

## Remaining before landing
A full suite was started at the end of this wake; log /workspace/nim-physics-cycle347/fulltest2.log. Next: confirm it is green, run nimble verify_pkg / nimble install, write the landed build note, mark OQ-S85-4 and OQ-S87-1 resolved, and increment cycle and builds_completed.
