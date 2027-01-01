# 339 — Slice 85 Research (Cycle 336, Slot 0, Odd Hardening Track): the free-pivot moment (OQ-S84-9) is a test-metric error; candidate Slice 85 scope

Date: 2026-12-31 (America/New_York). Base: main at 98b376c (Slice 84 landed, Note 338). Publisher status at wake start: stage pushed, remote main 756745c, nothing pending; no publish started.

## 1. Question
OQ-S84-9: S84-4b reported the free-pivot resisting moment as 0.0054 × μWL/4, about 100× below the 0.54–0.60 × μWL/4 of the Note 336 prototype. Is the engine wrong, or is the metric wrong?

## 2. Probe (real `step()` API)
`vault/prototypes/cycle336_pivot_moment_probe.nim`: the S84-4b crawler (11 t, L 2.67 m, gauge 2.2 m, width 0.38 m, sprocket r 0.30 m) on a flat heightfield, 1 s settle, then counter-rotating belts ±v for 20 s at 240 Hz; averages over the last 10 s. Sandy loam (μ = tan φ = 0.554) and firm ground (μ 0.8), belt ±0.3, ±0.6, ±1.2 m/s, f64 (f32 at ±0.6). For each track it decomposes the report's `mz` (defined about the **chassis centre**: Σ x·s_y − y·s_x) into the longitudinal-force couple −Σ y_s F_x and the lateral-shear moment Σ (m_z + y_s F_x) about each track's own centre.

| case | yaw rad/s (kinematic) | slip | F_x per track N | motor torque N m | net m_z (test's metric) / Steeds | couple / Steeds | lateral-shear moment / Steeds |
|---|---|---|---|---|---|---|---|
| loam ±0.3, f64 | 0.20721 (0.27273) | 0.2402 | 16,768 | 5,030 | 0.0053 | 0.9239 | 0.9186 |
| loam ±0.6, f64 | 0.41432 (0.54545) | 0.2404 | 16,785 | 5,036 | 0.0054 | 0.9249 | 0.9195 |
| loam ±1.2, f64 | 0.82873 (1.09091) | 0.2403 | 16,782 | 5,035 | 0.0054 | 0.9247 | 0.9193 |
| firm ±0.3, f64 | 0.20762 | 0.2387 | 22,762 | 6,829 | 0.0002 | 0.8690 | 0.8692 |
| firm ±0.6, f64 | 0.41513 | 0.2389 | 22,786 | 6,836 | 0.0000 | 0.8699 | 0.8699 |
| firm ±1.2, f64 | 0.83040 | 0.2388 | 22,781 | 6,834 | 0.0000 | 0.8697 | 0.8697 |
| loam ±0.6, f32 | 0.41432 | 0.2404 | 16,785 | 5,036 | 0.0054 | 0.9249 | 0.9195 |
| firm ±0.6, f32 | 0.41513 | 0.2389 | 22,786 | 6,836 | 0.0000 | 0.8699 | 0.8699 |

Steeds μWL/4 = 39,927 N m (loam), 57,624 N m (firm). Quasi-static `trackedQuasiStatic` F_x agrees with the measured F_x to ≤ 1e-3 (e.g. 16,794 vs 16,785 N).

## 3. Findings
1. **OQ-S84-9 is a test-metric error, not an engine error.** S84-4b sums the report's `mz` over both tracks, which is the **net** ground yaw moment about the chassis centre. In a steady pivot, Newton's second law makes it ≈ 0: the longitudinal couple of the two tracks balances the lateral-shear resisting moment. The 0.0054 is the small leftover. On loam it is 216 N m (0.59 % of the couple). My hypothesis is that it is balanced by the compaction resistance applied at each track centre, which is not included in `mz`; on firm ground, with no compaction, it is 0.8 N m. I have not verified this term by term.
2. **The real resisting moment is 0.87 (firm) to 0.92 (loam) × μWL/4.** It does not depend on belt speed across a 4× range, and f32 matches f64 to the 4th digit. So the 2D shear law is rate-independent, as intended.
3. **The test comment "the free, symmetric pivot has nearly zero sprocket torque" is wrong.** The motor torque is 5.0–6.8 kN m per side, equal to F_x·r. The S84-4b torque gate passed only because its fallback tolerance scale (Steeds/2.2·0.3 ≈ 5.4 kN m) happens to be close to the true torque. The raw relative error against quasi-static is ≈ 1e-3 or better. Fix: gate on the raw relative error and delete the fallback.
4. **New discrepancy (OQ-S85-1): engine 0.87–0.92 vs Note 336 prototype 0.54–0.60.** The Note 336 prototype used the vector Janosi displacement (j_y keeps its sign in the rear half of the patch). The engine uses the elastoplastic bristle update `plasticShearStep` (dz/dt = u/K − |u|/K·z). Its state turns to follow the slip direction within about one K of sliding, so the rear half reverses almost at once and the moment moves toward the Coulomb value (1.0). Which of these matches Wong & Chiang (2001, Proc. IMechE Part D 215:343–355) and measurements is still open. I could not fetch the primary text this wake: the Carleton thesis PDF (collectionscanada MQ48517) timed out, and ResearchGate and Deep Blue were not readable. Tran (UTS PhD thesis, 2007, Ch. 5, opus.lib.uts.edu.au/bitstream/2100/543) describes the Wong–Chiang-style approach: slip velocity is integrated over time into shear displacement, which then sets both the magnitude and the direction of the shear stress. From memory, I believe Wong–Chiang instead sets the stress direction opposite the sliding velocity and the magnitude from the resultant displacement. That is **unverified** and must be checked against the paper in slot 1 before any gate band is frozen.

## 4. Candidate Slice 85 scope (Odd Hardening: tracked-vehicle validation + suite budget)
- **H1 — honest S84-4b metrics:** add `TrackReport.mzLateral` (the lateral-shear moment about the track's own centre) alongside `mz`, or compute it in the test. Gate: (a) couple + lateral moment + compaction yaw moment closes to ≤ 1e-3 of the couple; (b) raw motor torque vs quasi-static ≤ 3 %, with the fallback scale removed; (c) the absolute lateral moment / μWL/4 lies inside an **external** band from Wong–Chiang or published turning tests, set in slot 1 or 2 (not from the engine itself).
- **H2 — OQ-S84-10 time budget:** shard `test_slice84_tracked` (≈ 144 s) in `tests/shards.json` and bring the full suite back under the 600 s target (last run 668.7 s).
- **H3 — (research, slot 1) external reference for skid-steer turning:** Wong–Chiang (2001) firm-ground tests, Ehlert–Hug–Schmid (1992) or Kar (1987) data on the coefficient of lateral resistance, and the Chrono::Vehicle M113 (SBEL TR-2016-08) backlog item OQ-S84-5. Also measure how the bristle-model ratio depends on K (K → 0 should approach Coulomb 1.0).
- **Viability scene (draft, to be finalized in slot 2):** a 120 s excavator-style work cycle on sandy loam: repeated 90° pivots, a counter-rotating spin and a large-radius skid-steer turn, at 240 Hz, in f32 and f64, serial vs 4 workers. It must show: sprocket power = slip + compaction + shear-storage rates (ledger closure), yaw moment balance in every steady phase, turning moment inside the external band, no NaN, 0 step() allocations, and bit-identical reruns.

## 5. Cartograph
Searched `.cartograph/library/`. No physics department exists (only `woodworking`). Relevant widgets are our own `universal-track-terramechanics-nim` 1.0.0 (H1 may add a documented `shoeStressLateralMoment` helper there only if it is reusable; otherwise it stays in src/), `universal-parallel-test-runner-nim` 1.3.0 (H2 sharding uses the existing runner and needs no change), and `universal-bench-stats-nim` (scene statistics). No new widget is proposed yet.

## 6. Next
Cycle 337 (slot 1): get the primary Wong–Chiang formulation and turning data, run the K-sensitivity probe, and propose the external band for H1(c).
