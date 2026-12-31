# 324 — Slice 81 probes (Cycle 321, Slot 1, Odd Hardening Track): CCD time-zero livelock from a rotational approach bound

Date: 2026-12-31 (06:17–06:40 EST). Publisher: stage `pushed`, nothing pending, no test run live at wake start.

## Question
OQ-S81-2 (Note 323): with the restitution-anchor fix applied, two CCD-on cases of the energy sweep still created energy (f32 v=10 m/s: Emax/E0 1.867; f64 v=30 m/s: 2.032).

## Finding 1 — it is a stall, not a collision
Per-body energy deltas at collision steps cancel (pair transfers, net dissipative). Tracking total energy per step (f32, v=10, CCD on) showed a steady rise from step ~225: bullet 12 sits at p = (1.9299, 1.0052, 0.0500), 9e−5 m from the right wall face, and **its position never changes** while gravity adds −0.1635 m/s per step to v_y (−0.78 m/s at step 200, −30 m/s at step 379). After each step: `ccdBodyToi[12] = 0`, `ccdBodyClamped[12] = 1`, `deltaPos = 0`. The body is frozen by CCD and banks kinetic energy until something releases it.

## Finding 2 — why the time-of-impact is 0
Debug build (`-d:ccdDebug`, scratch copy only): the wall–bullet pair returns `tsHit`, toi = 0, iterations = 1, n = (−0.99999, −0.0003, −0.0054), dispB = (−0.000196, 0.0044, −0.0258). The linear approach along n is `dot(dispA − dispB, n) = −3.3e−4` (separating). In `toiQApca` (universal-rotational-ccd3d-nim, `rotational_ccd3d_lib.nim` ~l.690 and the bridged copy ~l.963) the iteration-1 "within targetDist" gate adds a conservative rotational term `rBoundB·|dTheta × n0|`, where `rBound = computeAxisRadius(...)`, which for a sphere is `|c × u| + radius` = 0.05 m. With the bullet spinning, that term (~0.05 × |Δθ|) far exceeds 3.3e−4, so vApca0 > 0 and the pair counts as "approaching". `processCcdHits` then clamps the body at toi = 0, and `applyCcdImpactImpulse` returns early because the exact contact-point normal velocity is ≥ 0 — no impulse, no motion, same state next step: a livelock.

The bound is wrong for rounded shapes: the rounding shell (sphere radius, capsule radius, hull convexRadius) is rotation-invariant, so rotation can move the surface only through the core. The tight conservative bound uses the core's axis radius (sphere about its centre: 0).

## Fix candidates, tested on the scratch copy
- **A (core radius):** `coreAxisRadius` = `computeAxisRadius` minus the rounding radius (sphere, capsule, hull, triangle convexRadius; box unchanged). Used only for `rBoundA/rBoundB` in both `toiQApca` variants (iteration-1 gate and conservative advancement), not for swept AABBs. Needs the engine overload in `collision/rotational_ccd.nim` plus `coreAxisRadius` in the widget's `mixin` list.
- **B (time-zero guard):** in `evalCcdPair`, reject an iteration-1 `tsHit` when the exact point displacement at the witness point is separating (same test as `evalOverlappingCcdHit`). Built under `-d:ccdT0Guard`, convex–convex branch only.

Energy probe (`probe_energy.nim`, 25 cases × f32/f64, 600 steps; restitution-anchor fix included in both):
| Variant | Cases with Emax/E0 > 1.000 |
|---|---|
| anchor fix only (Note 323) | 2 of 50 (f32 v10 CCD 1.867, f64 v30 CCD 2.032) |
| anchor + B | 0 of 50 |
| anchor + A | 0 of 50 (CCD v10/30/60, base, 12 bullets checked; all 1.000) |

**Recommendation: A** fixes the cause in the widget and tightens conservative advancement for every rounded shape. B only covers the witness point, and a rotating box could approach at another feature. Keep B out unless a non-rounded stall appears. A livelock-detection assertion (a body clamped at toi = 0 without an impulse two steps in a row) is worth adding as a test probe, not as engine behaviour.

## Bench and existing CCD tests on the scratch copy (anchor + A)
The scratch tree was moved to `/tmp/np-c320-exp` (outside the repo so the repo's `config.nims` cannot add `src/` to the path; the first attempt under `build/` mixed both trees and failed with ambiguous symbols).
- `bench --scene=ccd_small_bullets --validate-hashes`: **runs in both precisions** (f32 median 0.0710 ms, hash 9E33C88867C9395F; f64 0.0935 ms, AE6EC74BDB423B0D). On main it aborts in f32.
- `test_slice13_rotational_ccd`: RCCD-1..10 OK. `test_slice43_ccd_and_scaling`: CCD-1..4 OK; SCALE-1 OK; SCALE-2 failed once on the first run (load average 2.4) and passed on the two reruns, consistent with the known timing sensitivity noted in OPEN_QUESTIONS.
- Full suite on the scratch copy started at 06:33 EST through `publish.sh run-locked -- bash -c 'cd /tmp/np-c320-exp && nimble test'`; log `build/c320/exp_fullsuite.log`. Cycle 322 reads it to list every changed golden hash/trace (OQ-S81-3). Not reported here because it had not finished.

## Cartograph
- Fix A changes **universal-rotational-ccd3d-nim** (installed in `cg/`, currently v1.2.0). Library files must not be edited in place: the build bumps the widget (1.2.0 → 1.3.0) with `coreAxisRadius`, tests (sphere spinning beside a wall: no hit; capsule/hull rounding subtracted; box unchanged), validates, checks in locally without publishing, and reinstalls into `cg/` (as done for universal-spatial-hash3d-nim 1.3.0 in Note 322).
- Searched the library for an existing approach bound that accounts for rounding radius: none; universal-thin-shell-ccd-nim and universal-contact-manifold3d-nim do not cover it.

- Candidate patch (anchor fix + coreAxisRadius, no debug code): `vault/prototypes/cycle321/slice81_candidate_fix.patch`. The widget hunk goes to the library through a version bump, not into `cg/` directly.

## Open questions
- **OQ-S81-2 (resolved in probe):** cause = rotational bound uses the full rounded radius; fix A.
- **OQ-S81-3:** read the scratch full-suite log; list changed hashes/traces with an independent check for each.
- **OQ-S81-4:** add a stall detector test (body clamped at toi = 0 with no impulse on consecutive steps) to the Slice 81 gates.
- **OQ-S81-5:** non-CCD speculative path checked: all 0 creation after the anchor fix; no further work.
