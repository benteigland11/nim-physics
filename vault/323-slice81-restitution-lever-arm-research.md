# 323 — Slice 81 research (Cycle 320, Slot 0, Odd Hardening Track): OQ-S79-10 root cause — restitution lever arms

Date: 2026-12-31 (05:39–06:10 EST). Publisher status at wake start: stage `pushed`, remote main 756745c, 4 local commits unpushed (Slice 80 work, normal until the nightly push). No test run live.

## Question
OQ-S79-10: `nimble bench` aborts in `ccd_small_bullets` (f32) with `npPostStep nfNonFinite nsBody[3].pos.x`. Build Slice 81 is odd, so it is a Hardening slice, and this is the item flagged "next hardening".

## Reproduction (this wake, local main 3d7b3ea)
`build/c320/bench --scene=ccd_small_bullets --validate-hashes` (release, ARC): aborts in f32 before printing a row, same diagnostic as recorded.

Probe `vault/prototypes/cycle320/probe_bullets.nim` (the bench scene, parametrized; 400 steps, dt 1/60):
- CCD on, 1/2/4 bullets at 10/30/60 m/s: all stable, max |v| ≈ launch speed, f32 and f64.
- CCD on, 16 bullets: f32 v=60 **fails at step 100** (the bench failure); f64 v=30 reaches max |v| 628 m/s.
- **CCD off, 16 bullets: fails too** — f32 at v=10/30/60 (steps 60/49/74), f64 at v=10/60 (steps 73/79).
So the bug is not CCD-specific and not f32-specific: f32 just hits it first in the bench configuration.

Probe `probe_bullets2.nim` (16 bullets, v=10, CCD off, e=0.9, μ=0.1, 4 substeps unless stated):
- restitution 0.0: stable in both precisions; 0.3/0.6: f32 overspeed; 0.9: NaN in both.
- wall half-thickness 0.02/0.1/0.5, friction 0/0.1/0.5, substeps 1/4/8/16: unstable in all, worse with more substeps.
- 5/6/8 bullets stable; 12 bullets fail (three bullets share a column once rows 3+ exist).

## Mechanism
Trace (`probe_trace.nim`, f64): at step 37 bullet 15 hits the left wall moving (−8.85, −5.42) m/s with ω_z = 111.6 rad/s and leaves with ω_z = −635.0 rad/s. A sphere (r = 0.05 m, m = 0.05 kg, I = 5e−5 kg·m²) with μ = 0.1 and normal impulse ≈ m·(8.85 + 8.51) = 0.87 N·s can gain at most r·μ·J/I ≈ 87 rad/s from friction; the observed change is 746 rad/s. Total KE+PE then grows 42.8 → 66.6 → 139.6 → 1145 J over steps 37–42.

Cause, in `applyRestitutionOneContact` (`solver.nim:388–390`) and `applyRestitutionColorChunkWide4` (`solver_simd.nim:425–427`): the lever arms are rebuilt as
`midCur = (pA_cur + rA + pB_cur + rB)/2; rA = midCur − pA_cur; rB = midCur − pB_cur`.
For a static wall, `pB_cur + rB` stays at the frame-start contact point while the sphere has moved up to v·dt ≈ 0.15 m (3 radii) during the step. The rebuilt rA picks up half of that tangential displacement, so a purely normal restitution impulse gets a tangential lever arm and injects spin (|r_t| ≈ 0.04 m × 0.87 N·s / I ≈ 700 rad/s, matching the trace). It also uses `normalMass` computed with the original rA, so the impulse is mismatched to the arm. The re-midpointing has been in place since Slice 4 (commit 0c6e4a9).

Reference: Box2D v3 `src/contact_solver.c`, `b2ApplyRestitution*`, uses the fixed body-relative anchors `rA = cp->anchorA; rB = cp->anchorB` with the stored `normalMass` (fetched 2026-12-31 from github.com/erincatto/box2d main). Current Box2D also gates on `compressionImpulse = totalNormalImpulse − restitutionImpulse > 0` and has an optional restitution-propagation mode; we match the gating except for the subtraction of a separately tracked restitution impulse.

## Verification of the fix candidate (scratch copy, src/ untouched)
Copied `src/` to `build/c320/exp/src` and replaced only those two pairs of lines with the stored `c.points[pi].rA/rB` (`w.points[pi].rA/rB` in SIMD). Energy probe `probe_energy.nim` (600 steps, max over steps of total KE+PE of bullets divided by initial; any value > 1 means energy creation since walls/ground are static and e < 1):

| Case | main f32 | main f64 | fixed f32 | fixed f64 |
|---|---|---|---|---|
| base (16, v10, no CCD, e .9) | NaN @60 | NaN @73 | 1.000 | 1.000 |
| wall half 0.1 / 0.5 | 1.09e8 / NaN @57 | 1.23e10 / 5.1e22 | 1.000 / 1.000 | 1.000 / 1.000 |
| friction 0 / 0.5 | NaN @173 / 2.03e10 | 2.21e5 / 1.719 | 1.000 / 1.000 | 1.000 / 1.000 |
| v30 no CCD / v60 no CCD | NaN @49 / NaN @74 | 4.065 / NaN @79 | 1.000 / 1.000 | 1.000 / 1.000 |
| v10 CCD / v30 CCD / v60 CCD | 28.5 / 4.105 / NaN @100 | 1.627 / 221.4 / 6.885 | **1.867** / 1.000 / 1.000 | 1.000 / **2.032** / 1.000 |
| substeps 1 / 8 / 16 | 1.442 / 32.6 / 3225 | 1.064 / 128.6 / 1.46e22 | 1.000 ×3 | 1.000 ×3 |
| 12 bullets | NaN @53 | 7.3e14 | 1.000 | 1.000 |

Restitution 0.0/0.3/0.6 and 5/6/8 bullets: 1.000 both before and after. The fix removes every NaN and every energy gain without CCD. **Two CCD-on cases still gain energy** (f32 v10: 1.867; f64 v30: 2.032), so there is a second, CCD-path source (OQ-S81-2).

## Cartograph
Searched `cg/` and `.cartograph/library/` for `applyRestitution`, `midCur`, restitution passes and TGS contact solvers. Only universal-hertz-mindlin-contact-nim mentions restitution (a coefficient-of-restitution damping model for DEM, not a rigid TGS pass). Related widgets: universal-contact-manifold3d-nim, universal-rotational-ccd3d-nim (CCD path for OQ-S81-2), universal-thin-shell-ccd-nim. No widget owns this code, so the fix stays in `src/nim_physics/dynamics/solver*.nim`. A post-solve restitution kernel widget is a possible later extraction once the CCD interaction is understood; not planned yet.

## Plan for cycles 321–322
- Cycle 321 (Slot 1): find the CCD-path energy source (OQ-S81-2): trace the f32 v10 and f64 v30 CCD cases with the fixed restitution; inspect TOI clamping/re-advance in rotational CCD and whether restitution bias is re-armed after a CCD sub-step. Count the golden hashes/trace lines that change with the anchor fix (65 test files use state hashes; 17 mention restitution) and check each against an independent quantity (restitution ratio of a single bounce, h1/h0 = e² — Note 013 measured 0.985 at e = 1.0).
- Cycle 322 (Slot 2): spec freeze for Slice 81: the anchor fix in both scalar and SIMD paths, any CCD fix, the bench repair, and gates. Draft gates: (a) energy-creation sweep from this note as a test (Emax/E0 ≤ 1 + tol) over restitution, wall thickness, friction, substeps, bullets, speeds, CCD on/off, f32 and f64, through `world.step()`; (b) single-sphere spin-in-wall-impact bound |Δω| ≤ r·μ·J/I (+tol); (c) `nimble bench` runs every scene in both precisions with hash validation; (d) serial = parallel and SIMD = scalar restitution bits; (e) then measure S79-7 per OQ-S79-10. OQ-S78-8 (8-worker determinism) is small enough to ride along.

## Open questions
- **OQ-S81-1:** restitution lever arms rebuilt from midpoints inject spin; fix = fixed anchors (Box2D v3). Verified on a scratch copy, not yet in src/.
- **OQ-S81-2:** with CCD on, energy still grows (f32 v10 1.867×, f64 v30 2.032×) after the anchor fix.
- **OQ-S81-3:** which golden hashes change with the fix, and independent checks for each.
