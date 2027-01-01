# 354 — Slice 87 build: restore allocation fixed, S85-2 spatial convergence measured (Cycle 347, Slot 3) — NOT LANDED YET

Date: 2027-01-01, 12:43 ET wake. Continues Notes 352–353.

## F1 closed — compressed smoke scene (test_slice87_scene)
The remaining failure was 1 step allocation in the restored run. Two causes:
1. `restoreWorldBytes` swapped in freshly decoded, exact-length transient contact buffers (contact cache prev, pair-event tracker prev, last contact events, last active contacts). The first step after restore regrew one of them.
2. A world that is freshly restored has never stepped. The serial run grows these buffers during its first, unaudited second.

Fixes:
- `snapshot.nim` applyStage: new `adoptKeepingCapacity` copies decoded data into the world's existing buffer when that buffer already has the capacity, and otherwise swaps as before. The data is identical, so hashes are unchanged.
- The example calls `reserveScratch(64, 256, 1024)` **before** `restoreWorldBytes`. Calling it after the restore would be wrong: reserveScratch clears the contact cache, and in the first attempt that made box hashes diverge between 8 and 10 s (crawler hashes reconverged once the boxes were removed).

Result: `--smoke` prints SMOKE PASS in both precisions. Serial = 4 workers = restored hash stream (f64 12215068069658688977, f32 13511338692770948880), 0 allocations in all runs.

Targeted tests (run-locked): PASS test_slice87_scene (2), test_slice87_determinism (18), test_slice53_snapshot_rollback (18), test_slice57_snapshot_subsystems (14), test_slice61_snapshot_wave2 (16), test_slice63_snapshot_wave3 (18), test_slice65_snapshot_wave4 (20).

## F2 — S85-2 spatial residual is second order in cell size (measured)
Probe: probe_s852.nim, f64, mu 0.8, with the cell count changed only for this experiment through a temporary `-d:s87Shoes` define, which was reverted. Values are engine minus bristle-reference ratio, in units of 1e-3:

| K | belt | legacy (n = 20) | continuous n = 20 | n = 40 | n = 80 |
|---|---:|---:|---:|---:|---:|
| 0.005 | 0.3 | −2.41 | −2.93 | −2.37 | −2.25 |
| 0.005 | 1.2 | −2.24 | −3.04 | −2.48 | −2.35 |
| 0.025 | 0.3 | −1.74 | −1.86 | −1.17 | −1.02 |
| 0.025 | 1.2 | −1.20 | −1.81 | −1.14 | −1.00 |

Reading:
- At K 0.005 the floor the results approach (≈ −2.2e-3) is also where legacy converges with more shoes; it is model-versus-reference, not discretization.
- The continuous excess over that floor falls about 4–5× per halving of the cell size (0.72 → 0.15 → 0.03 at K 0.005, belt 0.3): second-order spatial (midpoint-quadrature) error of the fixed 20-cell grid.
- At K 0.005, belt 1.2 with n ≥ 40, a small dependence on substeps remains (−2.48 / −2.60 / −2.64 for 1 / 2 / 4 substeps).

Options for the next wake, in preference order. All are still hunches to test:
1. Second-order sub-cell correction of the lateral-stress moment: add (dx/12)·area·Δσy across each cell, taken from limited neighbour differences, with ghost value 0 at the entry face. It must be applied as a real torque on the chassis and the ground reaction, and booked in the ledger.
2. Decouple the number of transport cells from the 20 shoes (for example 2 cells per shoe). Simple, but costs performance: currently 1.085–1.107× legacy, gate ≤ 1.25×. Changing cell count is a spec change and needs its own note.
Do not loosen the 3e-3 gate.
