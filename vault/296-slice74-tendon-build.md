# Note 296 — Build Slice 74: 3D tendons, pulleys, winches and muscles (Cycle 295, Slot 3, Even Creative Physics Track)

Spec: Note 295 (frozen Cycle 294), following research Note 293 and integration probes Note 294.

## Built
- Generic `T: SomeFloat` public handle-based API in `src/nim_physics/dynamics/tendon.nim` and included `world_tendon.nim`, exported through `nim_physics`. Supports weighted spatial branches, sliding via-points, sphere and infinite-cylinder wrapping with side sites, fixed hinge/prismatic tendons, elastic, hard and bilateral elastic laws, winches, muscles and rupture. The muscle is a control/animation model, not an experimentally validated one.
- Integrated into serial, team and island TGS solvers, island connectivity, sleeping and waking, lifecycle cascades, variable-mass center-of-mass shifts and numerical faults. `snapshot_tendon.nim` adds the conditional `TEND` chunk (bit 14, rank 23).
- Worlds with tendons reserve parallel broadphase buffers per worker. Before this change, the 4-thread benchmark made 4 allocations on frame 79 (zero-based 78), when approaching bodies first overlapped in the broadphase. Tendon-free worlds retain the previous path.
- Added `examples/tendon_crane.nim`, benchmark scene `tendon_world` (serial and parallel), and eight test executables for S74-1..16, including an additional ARC executabl e covering both precisions.
- **API detail:** `tendonInfo`, `tendonPath`, `tendonBranchPath` and `tendonJacobian` are declared as `proc` rather than `func`; signatures otherwise match the spec, and the tests check that repeated queries do not change the world hash.

## Cartograph
- Reused installed widgets through `cg/`: `universal-onb3d-nim` (antipodal fallback), `universal-quat3d-nim` (local attachments and history), `universal-finite-check-nim`, `universal-binary-codec-nim`, `universal-fp-state-hash-nim`, `universal-bench-stats-nim` and `universal-union-find-nim` through the existing engine wrappers.
- Extracted self-contained `universal-tendon3d-nim` 1.0.0 into `cg/universal_tendon3d_nim`, with tests and an example. All 12 widget tests passed (6 each for f64 and f32), including preallocated repeated evaluation with `-d:nimAllocStats`. `cartograph validate` succeeded; checked in with `cartograph checkin cg/universal_tendon3d_nim --no-publish`. Installed source, tests, example and manifest are identical to the local library copy. The engine imports the widget from `cg/`. No production deployment, release or merge.

## Gate results
All pairs below are f64 / f32. No frozen tolerance was weakened.

| Gate | Result |
|---|---|
| S74-1 | **met** — 555 of 600 random cases retained, 173 wrapped; max length error 8.882e-16 / 6.997e-07 m; max Jacobian error 9.503e-10 / 2.933e-06. |
| S74-2 | **met** — lift-off maximum length change 0.00004442 / 0.00004447 m, two transitions, no route switch; full orbit has one jump at 315.0° and one switch, both precisions. |
| S74-3 | **met** — equilibrium extension 0.0981000 / 0.0981001 m, tension 19.6200000 / 19.6200008 N. Frequency relative errors at 4 → 16 substeps: f64 5.6450e-4 → 2.6729e-5 and 9.4128e-4 → 4.4626e-5; f32 5.6791e-4 → 2.6392e-5 and 9.4193e-4 → 4.4262e-5. |
| S74-4 | **met** — Atwood velocity 1.962 m/s and tension 23.544 N in f64; counterweight acceleration 1.4014286 / 1.4014246 m/s²; maximum violation 8.882e-16 / 9.537e-07 m. |
| S74-5 | **met** — drum acceleration 0.3773077 / 0.3773071 m/s²; prismatic Jacobian error 2.676e-11 / 2.974e-09; free hinge angular momentum drift 1.388e-17 / 3.433e-08. |
| S74-6 | **met** — hard and elastic winches lift 0.5 m; activation at one time constant 0.63212056 / 0.63212055; muscle shortening speed capped at 2 m/s; finger closes to 0.502501 rad and reopens to 0.037693 rad. |
| S74-7 | **met** — 42 damping cases; worst relative energy gain 6.944444e-4 / 6.947412e-4. |
| S74-8 | **met** — six cases, 120 frames each. Hard sphere angular drift 1.156e-09 / 2.165e-07; muscle linear drift 1.681e-15 / 1.434e-06; maximum muscle relative energy gain 2.133e-11 / 3.965e-07. |
| S74-9 | **met** — hard and elastic cranes lift, lower onto the floor, become slack and re-lift to the same height; resting penetration 2.761e-04 m. One rupture event at threshold 5 N, none at 50 N. Restitution residual outward speed 0 in both precisions; maximum violation 0 / 1.907e-07 m. |
| S74-10 | **met** — 180 Cartesian cases plus 10 additional cases and 10 corner cases; no non-finite values. Maximum normalized momentum drift 1.584e-15 / 1.344e-06; maximum hard violation 2.842e-14 / 1.526e-05 m. |
| S74-11 | **met** — 19 invalid definitions rejected; center-of-mass invariant maximum error 7.994e-15 / 3.017e-05 m; lifecycle, fault and rollback checks pass. |
| S74-12 | **met** — eight team/island variants per precision match serial hashes; static and kinematic winches advance correctly. All four wake triggers wake the connected bodies after 60 unchanged sleeping frames. |
| S74-13 | **met** — isolated tension 18.94736842 N (f64) for 1, 2 and 8 iterations with relaxation on or off; chain tensions 39.133833 / 29.340062 N approximately (f64, warm start and relaxation); slack release produces exactly zero tension. |
| S74-14 | **met** — seven execution modes × 120 frames, zero differing hashes in both precisions. ARC and ORC produce identical 120-frame digests for team and island scenes. Maximum transformed-trajectory error: f64 3.025e-14 m, f32 2.265e-05 m; maximum f32/f64 difference 1.327e-06 m. |
| S74-15 | **met** — snapshots during wrapping, activation and winching, and after rupture/removal, restore and continue identically; six corrupted snapshots rejected without changing the destination. All 144 tendon-free reference traces per precision match. |
| S74-16 | **met** — full `publish.sh run-locked -- nimble test`: 103 files, 1156 OK, 0 failures, wall 1730.4 s (exit 0). The eight new Slice 74 executables are new to the timing baseline. |

S74-2 timing: route history is committed at the beginning of substep preparation, while end-of-frame queries report current geometry. The orbit test therefore requires exactly one switch, in the frame showing the length jump or at the next preparation, and also runs an aligned orbit.
S74-3 fixture: the two-free-body oscillation uses a bilateral fixed tendon on a prismatic joint, because a unilateral cable becomes slack while contracting.

## Example and benchmark
- `examples/tendon_crane.nim` (exit 0): hard crane suspends at 0.80000 m with tension 19.62000 N, lifts to 1.20000 m, lowers to rest at 0.24972 m with tension 0, and re-lifts to 1.20000 m; the elastic crane follows with 0.0196 m stretch (0.78038 → 1.18038 m). Widget example: cable length 5.5744 m, muscle activation 0.6321, impulse 0.1380 N s.
- `tendon_world` benchmark (exit 0, 0.00 allocs/step in every row; serial and 4-thread hashes match per precision):

| Scene | Precision | Median (ms) | IQR (ms) | p95 (ms) | Steps/s |
|---|:---:|---:|---:|---:|---:|
| tendon_world (T=1) | f32 | 1.9842 | 4.0720 | 6.1862 | 504.0 |
| tendon_world_par (T=4) | f32 | 1.6469 | 14.4229 | 16.0076 | 607.2 |
| tendon_world (T=1) | f64 | 2.0617 | 0.1290 | 2.2821 | 485.0 |
| tendon_world_par (T=4) | f64 | 14.6915 | 3.9019 | 16.0668 | 68.1 |

The benchmark ran at 01:23 local, when the full suite was starting, so these timings may reflect contention. Even so, the f64 4-thread median being about 7× the serial median, and the wide f32 4-thread IQR, are recorded as OQ-S74-15 and not explained away.

## New open questions
- **OQ-S74-15:** `tendon_world_par` (T=4) f64 median 14.69 ms vs serial 2.06 ms, plus wide f32 T=4 IQR. Re-measure on a quiet machine. If it persists, profile the per-worker broadphase reservation and team/island tendon rows.

