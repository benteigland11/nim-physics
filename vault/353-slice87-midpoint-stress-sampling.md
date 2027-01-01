# 353 — Slice 87 build amendment: midpoint stress sampling in continuous mode (Cycle 347, Slot 3) — NOT LANDED YET

Date: 2027-01-01, 12:17 ET wake. Amends the frozen method (Note 350 §3) after the measured S85-2 failure in Note 352. No gate tolerance is changed.

## Change
In continuous mode the cell stress used for the chassis force, the ground reaction, the slip-dissipation ledger and the dynamic-ground work correction is now evaluated from the shear after a **half-substep constant-slip bristle update**: plasticShearStep(j, u, h/2, K) with the start-of-step slip u, instead of the start-of-step shear j. The value is stored per cell in the new scratch `TrackedYawControl.cellTau[side]` (allocated in allocateTrackedYawBuffers at registration and restore, not hashed and not persisted), so the force and the ledger use identical stress. Legacy mode is unchanged bit for bit.

Why: start-of-step sampling lags the fixed-cell transport by O(|u| h / K), which made continuous mode under-predict turning resistance by an amount that halved with each doubling of substeps (Note 352 table).

## Measured effect (probe /workspace/nim-physics-cycle347/probe_s852.nim, f64, mu 0.8; engine minus bristle-reference ratio)

| K | belt | before, 1 substep | after, 1 substep | after, 2 substeps | after, 4 substeps | ledger rel. (after) |
|---|---:|---:|---:|---:|---:|---:|
| 0.005 | 0.3 | −3.316e-3 | −2.933e-3 | −2.938e-3 | −2.940e-3 | 2.0e-16 |
| 0.005 | 1.2 | −4.810e-3 | −3.044e-3 | −3.161e-3 | −3.196e-3 | 0 |
| 0.025 | 0.3 | −2.261e-3 | −1.857e-3 | −1.864e-3 | −1.867e-3 | 3.2e-16 |
| 0.025 | 1.2 | −3.472e-3 | −1.810e-3 | −1.847e-3 | −1.863e-3 | 0 |

The time-discretization error is gone: results no longer depend on the substep count (they match the h → 0 extrapolation from Note 352). Ledger still closes to round-off.

## Targeted tests after the change (publish.sh run-locked, NIM_PHYSICS_TEST_ARGS --only …)
PASS: test_slice87_determinism (18), test_slice87_kernels (18), test_slice87_lowspeed_yaw (58), test_slice87_sweep (32), test_slice85_sweep (18, including the S87-1 trend trio), test_slice84_tracked (18), test_slice84_dozer_scene, test_slice83_allocs (20, after updating its bench counts for the two new Slice 87 scenes: expand ci 130/39, all 175/47, manifest 86).

Still failing:
1. **test_slice85_turning S85-2** (bristle ≤ 3e-3): worst dBr is now 3.436e-3 (mu 0.5, K 0.005, belt ±1.2; CV 1.4e-4), down from 5.204e-3. mu 0.8, K 0.005, belt ±1.2 gives 3.044e-3. Every K = 0.025 case is ≤ 1.86e-3. What remains is a **spatial** error of the fixed 20-cell quadrature at K = 0.005, where the cell (0.134 m) is 27 K long. Legacy scores 2.2–2.4e-3 here because its moving shoes time-average over every position. Hunches for the next wake, not yet established: a sub-cell stress-centroid or moment correction from the MUSCL slope (the moment ∫x z dx picks up slope·dx²/12), or an exact sub-cell entry profile for the first cell.
2. **test_slice87_scene** compressed smoke: the box-handle fix from Note 352 works (box creation and removal now pass, and serial = 4 workers = restored hash in both precisions: f64 12215068069658688977, f32 13511338692770948880). But the restored run records **1 step allocation** in both precisions (serial and parallel: 0). The restored world starts with boxes already present, so a likely cause, still to be verified, is a contact or pair buffer growing on the first step after restore.

The 190 s viability results in Note 352 were measured **before** this change and must be re-run.

## Next wake (still Slot 3, cycle 347)
1. Fix the restored-run allocation: find what grows, and reserve it on restore.
2. Close the S85-2 spatial residual at K = 0.005 without loosening the gate.
3. Re-run the targeted tests, the full 190 s scene matrix, the full suite, verify_pkg and nimble install; then land.
