# 326 — Slice 81 build: work-in-progress handoff (cycle 323)

Status: **WIP on branch `slice81-wip`** — cycle stays 323, builds_completed stays 80.
Spec: Note 325. Everything below was measured this wake with `tests/test_slice81_restitution_ccd{,32}.nim`
(compiled with the repo config, -d:speed via .nims) and probes under /tmp (not committed).

## Landed on the branch
- Restitution on stored anchors rA/rB (scalar `solver.nim` and SIMD `solver_simd.nim`; the
  SIMD edit initially left orphaned `packVec3x4` continuation lines — fixed, `halfV` removed).
- Widget universal-rotational-ccd3d-nim 1.3.0 (`coreAxisRadius`), installed in `cg/`; engine overloads in
  `collision/rotational_ccd.nim`.
- S78-9 determinism gate now 5 modes (serial, parallel 1/4/8, tryStep) — closes OQ-S78-8 once green in suite.
- **New fix found by S81-1:** `world.nim` `processCcdHits` skips a **time-zero** hit whose relative normal
  velocity at the start pose is not closing (`ccdHitApproachingAtStart`). Cause (probe, f64, e=0, nb=12, v=10,
  CCD on): a column of touching spheres (gap 5e-5 m < targetDist 1e-4) against the wall got toi=0 hits
  (pairs 3-7, 3-11 with n=+y) every step; `applyCcdImpactImpulse` returned on vn >= 0, so the bodies were frozen
  at y≈0.5 m while gravity kept adding velocity (|v| grew 0.1635 m/s per step = g·dt). Emax/E0 10.97 (current
  tree) / 15.93 (HEAD baseline worktree) → 1.0000 after the fix. Pre-existing bug, not caused by Slice 81.

## Gate results this wake
float64: **ALL SLICE 81 CHECKS PASSED** (S81-1 108 cases worst Emax/E0 1.000000, pump control 1.6377;
S81-2 μ=0.1 |Δω| 59.74 ≤ 84.08, μ=0.5 157.36 ≤ 420.38, μ=0 6.4e-5; S81-3 27 cases 0 stalls, min moved 0.9804;
planted control full bound 3.171e-2 > 0, core −3.323e-4; S81-5 0 tunnelled; S81-7 serial = T1/T4/T8 all four configs).

Spec amendment (S81-2, μ=0): Note 325 froze |Δω| ≤ 1e-9·|ω|, which assumed an exactly radial contact normal.
Measured f64 |Δω| = 6.4e-5 with e=0.9 and 3.4e-5 with e=0, identical with CCD on or off, so it comes from the
discrete sphere-box manifold (lever error ≈3.5e-9 m ⇒ normal tilt ≈7e-8 rad). HEAD baseline gave 587 rad/s
for the same case (midpoint anchors). Gate now bounds the lever error: tol = r·tilt·Jn/I with tilt 1e-6 rad (f64),
1e-3 rad (f32).

float32: **10 failed checks** (not yet fixed):
- S81-1: e=0, v=10, CCD on, nb ∈ {8,12,16}: Emax/E0 5.75 / 13.15 / 14.04 (+1 more case) — same livelock as above;
  in f32 the start-pose vn of the frozen pairs is presumably slightly negative from rounding, so the new guard does not fire.
- S81-2 μ=0: |Δω| = 2.479 rad/s (≈2% of ω0) — implies normal tilt ≈3e-3 rad.
- S81-3: 5 cases at gap 1e-5 m clamp at toi=0 on consecutive steps (moved check still passes, min 0.9797).

Diagnosis hypothesis (to verify next wake): all three are the f32 absolute-coordinate normal noise of OQ-S81-6 —
witness points near |x|≈2 have ulp 2.4e-7, so a 1e-5 m gap gives a direction error of order 1e-2.
Candidate fix: call `toiQApca` (and check the sphere-box manifold) in B-relative coordinates — shift both
RigidMotion.pos0 by −mB.pos0 (translation-invariant; Sterbenz makes 1.93−2.0 exact), shift points back.
Call sites: world.nim sweepShapeRotational (~1353/1389/1469) and the pair CCD path (~2390). This will change
f32 goldens → follow S81-8.

## Still to do (Note 325 build order)
f32 fix above → slice13/slice43 CCD tests and in-repo widget test → S81-8 golden updates (f32 fracture, S67-9 /
S68-8) with independent checks → nimble bench (S81-6, S79-7) → full suite via publish.sh run-locked, verify_pkg,
bench_allocs → final build note, INDEX/OPEN_QUESTIONS/ARCHITECTURE, cycle 324 / builds 81, merge to main.

## Wake 2 (cycle 323, 07:41–07:55 EST) — float32 progress on `slice81-wip`
- `toiQApca` now runs in B-relative coordinates (rotational_ccd.nim: public wrapper shifts both motions by
  −mB.pos0, shifts witness points back; the old dispatcher is `toiQApcaAbs`). Translation-invariant; S81-7 hashes
  stayed serial = parallel. On its own it did **not** clear any f32 failure (hypothesis above only partly right).
- The time-zero guard became `ccdHitApproachingAtStart` v2: clamp a t=0 hit only if the pair is closing
  (vn < 0 at the start pose) **and** the step's relative displacement at the contact point closes more than
  0.25 × the dynamic convex body's inscribed radius (the CCD trigger uses 0.5×). Probe (f32, gap 1e-5,
  ω_x = 5): before, toi = 0 every step, x frozen at 9.947e-6 m from the face and vx driven −0.0117 → −0.1325 by
  the impact impulse on a noisy normal; f64 never clamped.
- Results now: **f64 ALL SLICE 81 CHECKS PASSED** (unchanged numbers). **f32: 1 failed check left.**
  S81-1 108 cases, worst Emax/E0 1.000000 (pump control 1.4470); S81-3 0 stalls, min moved 0.9801; S81-5 0 tunnelled.
- Remaining f32 failure S81-2 μ=0: |Δω| = 2.479 rad/s. Probe facts: e=0 gives 1.305, e=0.5 1.957, e=0.9 2.479;
  CCD off; all in the impact step (Δω_y ≈ +0.28…0.54, Δω_z ≈ −1.27…−2.42); **independent of scene position**
  (offsets (0,0), (2,−1), (2,0), (0,−1), (100,0) → 1.305/1.305/1.305/1.305/1.297), so it is NOT absolute-coordinate
  noise. HEAD main gives the same 1.305 at e=0 (and 428 / 589 at e=0.5 / 0.9), so it is pre-existing and not from
  the restitution change. f64 shows 3.4e-5 for the same case. The analytic sphere-box path gives an exactly axial normal,
  so the torque probably comes from the solver side (an f32-specific lever arm or another angular term during the
  contact step). Next: dump the solver point (rA, rB, normal, t1/t2, impulses) for this contact in f32 vs f64.
- Do not relax the f32 S81-2 tolerance to hide this: a 1.2 % spin change from a frictionless contact is a real defect.
