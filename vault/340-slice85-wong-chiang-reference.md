# 340 — Slice 85 Research (Cycle 337, Slot 1, Odd Hardening Track): Wong–Chiang shear-direction rule and an independent pivot-moment reference (OQ-S85-1)

Date: 2026-12-31 (America/New_York). Base: main at c4fa49b (Note 339). Publisher: stage pushed, nothing pending; no publish started.

## 1. Source check
- Primary paper: J.Y. Wong and C.F. Chiang, "A general theory for skid steering of tracked vehicles on firm ground", Proc. IMechE Part D 215 (2001) 343–355. I still could not read it directly. The collectionscanada MQ48517 link returns an HTML page, not the PDF.
- Secondary source I did read: F. Güran, *Handling Analysis of Tracked and Wheeled Military Vehicles*, MSc thesis, Hacettepe University (supervisor S. Ç. Başlamışlı), §2, citing Wong & Chiang [3]. It states the theory's assumptions as: firm ground, and **"the direction of the shear stress is opposite to direction of the sliding velocity"**. The magnitude is τ = pμ(1 − e^(−j/K)), with shear displacement j = ∫V_j dt (eqs. 2.4–2.6). It defines the lateral coefficient from the turning-resistance moment M_T. The thesis prints μ_w = WL/(4M_T); from the definition M_T = μ_t W L/4, this looks inverted, and I use μ_t = 4M_T/(WL). The thesis also reports that Wong & Chiang's theory matched measured sprocket torque and lateral coefficient vs turn radius (its Figs. 7–8; I could not read the values from the figures).
- This corrects Note 336 and my Note 339 recollection. The Note 336 prototype pointed the stress along −j (the "vector Janosi" rule). That rule does **not** follow Wong–Chiang's stated assumption.

## 2. Independent quasi-static solver
`vault/prototypes/cycle337_pivot_law_solver.ts`: one track at y = −B/2 with belt +v_b, uniform pressure, firm μ 0.8, 11 t, L 2.67 m, B 2.2 m, b 0.38 m. Each shoe is integrated from the leading edge (80 shoes × 120 sub-steps). The steady yaw rate is found by bisection on the condition *longitudinal couple = lateral-shear moment*, which is exactly the free-vehicle balance shown in Note 339. It does not share any code with the engine.

| law | K m | slip | ratio M_T/(μWL/4) | sprocket torque N m |
|---|---|---|---|---|
| Coulomb | any | 0.2437 | 0.8910 | 7,002 |
| Wong–Chiang (−û direction, |j| resultant) | 0.005 | 0.2435 | 0.8902 | 6,995 |
| Wong–Chiang | 0.025 | 0.2396 | 0.8766 | 6,888 |
| Wong–Chiang | 0.1 | 0.2272 | 0.8292 | 6,516 |
| Wong–Chiang (path-length magnitude) | 0.025 / 0.1 | 0.2396 / 0.2273 | 0.8766 / 0.8301 | 6,888 / 6,522 |
| engine bristle law (plasticShearStep) | 0.005 | 0.2432 | 0.8900 | 6,993 |
| engine bristle law | 0.025 | 0.2391 | 0.8710 | 6,844 |
| engine bristle law | 0.1 | 0.2186 | 0.7646 | 6,008 |
| vector Janosi (Note 336 rule) | 0.025 | no steady pivot: the net moment stays positive up to zero slip; the lateral moment peaks at 0.26 | — | — |

**Engine vs the solver's bristle row (firm, K 0.025, ±0.6 m/s, Note 339 step() probe):** slip 0.2389 vs 0.2391, ratio 0.8699 vs 0.8710, torque 6,836 vs 6,844 N m. All agree to ≤ 1.3e-3.

## 3. Findings
1. **OQ-S85-1 resolved.** The 0.54–0.60 in Note 336 came from the vector-Janosi direction rule, which contradicts Wong–Chiang. Under the Wong–Chiang rule, the pivot moment is 0.877 × μWL/4 at K = 0.025. The engine gives 0.870 (−0.7 %).
2. **In a free pivot the Coulomb limit is 0.891, not 1.0.** The 24 % longitudinal slip tilts the sliding direction, which reduces the lateral component of the stress. So μWL/4 is an upper bound and was never the right target.
3. **The bristle law and Wong–Chiang agree when K is small but drift apart as K grows** (K/L 0.0094: −0.7 %; K/L 0.037: −7.8 %). The bristle state forgets direction over about one K of sliding, while Wong–Chiang's magnitude keeps growing with the whole history. All shipped soils use K = 0.025 m (sandy loam via the tire widget; firm default 0.025), so today's scenes sit in the small-gap regime. → **OQ-S85-2 [P2]:** either add an opt-in Wong–Chiang shoe law (stress opposite the slip velocity, magnitude from the resultant `|j|`), or document the bristle law's valid range (K/L ≤ 0.02 for ≤ 1 % pivot error).
4. The S84-4b sprocket-torque tolerance scale can now be dropped: an external quasi-static solver predicts the torque to 1.2e-3.

## 4. Updated Slice 85 plan (to freeze in slot 2)
- **H1 (gates, f32 + f64, real step()):** (a) the report gets `mzLateral`, the lateral-shear moment about each track's own centre. (b) Yaw-moment closure: couple + lateral + compaction ≤ 1e-3 of the couple. (c) Pivot ratio vs the **independent Wong–Chiang solver** (ported into the test as a reference, not engine code) within 2 % at K 0.005 and 0.025, firm and loam, belt ±0.3/±1.2. (d) Sprocket torque vs the same solver within 2 %. (e) Sweep K ∈ {0.005, 0.025, 0.1} × μ ∈ {0.5, 0.8}. Record the bristle-vs-Wong–Chiang gap at K 0.1 as a known model difference with a fixed ceiling of 10 % unless OQ-S85-2 adds the Wong–Chiang law. (f) Planted error: a 5 % scaled lateral stress must fail (c).
- **H2:** shard test_slice84_tracked and restore the full suite to ≤ 600 s.
- **Viability scene:** 120 s excavator-style work cycle (Note 339 draft), extended with a large-radius turn phase so the turn-radius trend, not just the pivot point, can be compared with the Wong–Chiang solver.

## 5. Cartograph
No change from Note 339: no widget implements Wong–Chiang. If OQ-S85-2 adds the law, it belongs in `universal-track-terramechanics-nim` as a 1.1.0 minor bump (a new `wongChiangShoeStress`), validated with `cartograph validate` before check-in.

## 6. Next
Cycle 338 (slot 2): spec freeze. Decide whether OQ-S85-2 is in scope, and finalize the gate numbers and the viability-scene script.
