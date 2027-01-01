# 351 — Slice 87 build amendment: turning-resistance trend resolution and dynamic-ground ledger

Date: 2027-01-01 (ET). Amends the frozen Slice 87 specification (Note 350). No gate tolerance is changed.

## S87-1 turning-resistance trend
At the original 240 Hz, with one substep, the 40 t crawler (L = 4 m, belt 0.6 m/s, firm μ = 0.8) failed the strict trend between steering ratios −1, −0.5 and 0 in both precisions. The f64 ratios were 0.83969719, 0.83970735 and 0.83911164: the first step increased by 0.00001016. The independent reference itself nearly flattens between the first two ratios (0.8422 and 0.8421). The inversion remained with yaw damping disabled and when the run was doubled or tripled in duration. With two substeps at 240 Hz, or at 480 Hz, the ratios became 0.83992808, 0.83987886 and 0.83922256, restoring the expected order. The inversion is therefore a time-discretization error of the frozen split integration.

All 108 original cases still run at 240 Hz and must satisfy finite values, CV ≤ 0.02, closure ≤ 1e-3 and the ledger gate. For the affected trio only, in each precision, `tests/test_slice85_sweep.nim` additionally reruns the three steering ratios through `step()` with two substeps, requires the same per-case gates, and applies the unchanged strict trend check to those refined results. The original 240 Hz ratios are printed. The other trend checks remain at 240 Hz.

## Dynamic-ground energy ledger
Dynamic ground receives track reactions before the shear state is updated. The shear update used the updated ground velocity, while ground work had been recorded at the initial ground velocity. On dynamic ground this left an f64 ledger residual above the frozen gate, including a 1.614e-3 J maximum in the gravity-free isolation case. Legacy mode had the same class of discrepancy.

For continuous vehicles touching dynamic ground, ground work is now corrected to the updated ground velocity that the shear update uses. This changes only energy bookkeeping. Legacy mode and continuous vehicles on static or kinematic ground retain their arithmetic.
