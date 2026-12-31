# 325 — Build Slice 81 SPEC FREEZE: restitution anchors + CCD rounded-shell approach bound (Cycle 322, Slot 2, Odd Hardening Track)

Inputs: Note 323 (restitution lever-arm root cause), Note 324 (CCD toi = 0 livelock), candidate patch `vault/prototypes/cycle321/slice81_candidate_fix.patch`. Closes OQ-S79-10, OQ-S81-1..4; OQ-S78-8 rides along.

## Changes (exact)
1. **Restitution anchors** — `src/nim_physics/dynamics/solver.nim` `applyRestitutionOneContact` and `solver_simd.nim` `applyRestitutionColorChunkWide4`: delete the `pAcur/pBcur/midCur` rebuild; use the stored `points[pi].rA/rB` with the stored `normalMass` (Box2D v3 `b2ApplyRestitution`). Update the module header comment (line 9). No other solver path changes.
2. **CCD core axis radius** — new `coreAxisRadius` overloads (ConvexShape and TriShape) = `computeAxisRadius` minus the rounding radius (sphere `radius`, capsule `capsuleRadius`, hull/triangle `convexRadius`; box unchanged), clamped at ≥ 0:
   - widget **universal-rotational-ccd3d-nim 1.2.0 → 1.3.0** (`rotational_ccd3d_lib.nim`: both `toiQApca` variants use `coreAxisRadius` for `rBoundA/rBoundB`; add `coreAxisRadius` to the bridged variant's `mixin`). Swept AABBs and `computeAxisBounds` keep the full radius.
   - engine overloads in `src/nim_physics/collision/rotational_ccd.nim` (the bridged path resolves them by mixin).
   - Do it through Cartograph: edit a working copy, bump version + changelog, add widget tests, `cartograph validate`, `cartograph checkin --no-publish`, reinstall into `cg/` and restore any hidden metadata files the CLI omits (Note 322 procedure). Never edit `.cartograph/library/` in place.
3. **Not included:** the time-zero witness-point guard (Note 324 variant B) — rejected because it ignores rotation at other features.

## Gates (float32 and float64; all through `PhysicsWorld.step()`)
| Gate | Requirement |
|---|---|
| S81-1 energy sweep | The Note 323/324 scene (ground + two thin walls at ±2 m, r = 0.05 m spheres, m = 0.05 kg, 600 steps, dt 1/60): restitution {0, 0.3, 0.6, 0.9} × bullets {5, 8, 12, 16} × speed {10, 30, 60} × CCD {off, on} (subset ok if runtime > 60 s; must include every case of Note 324's table) plus wall half {0.02, 0.1, 0.5}, friction {0, 0.1, 0.5}, substeps {1, 4, 8, 16}. Every case finite and max over steps of (KE + PE)/E0 ≤ 1 + 1e−3. Planted control: the old midpoint arms (test-local reimplementation of the restitution pass applied to a copied contact) must fail on the base case. |
| S81-2 single impact spin bound | One sphere, v = (−8.85, −5.42, 0), ω_z = 111.6, hits a static wall with e = 0.9, μ = 0.1: |Δω| ≤ r·μ·J_n/I · 1.05 + 1e−6, J_n measured from Δv_n. Also μ = 0 ⇒ |Δω| ≤ 1e−9·|ω| (f64), 1e−4 (f32). |
| S81-3 CCD stall | Spinning sphere (|ω| ∈ {5, 30, 200} rad/s, axes x/y/z) resting 1e−5…1e−3 m from a wall, sliding tangentially under gravity, CCD on: position changes every step by ≥ 0.5·|v_t|·dt; no step with `ccdBodyToi == 0` and no impulse on two consecutive steps. Planted control: full-radius bound (widget 1.2.0 formula, test-local) reproduces the stall. |
| S81-4 widget unit | `coreAxisRadius`: sphere at the COM → 0; offset sphere → |c×u|; capsule/hull rounding subtracted; box = computeAxisRadius. toiQApca: spinning sphere separating linearly at grazing distance → tsSeparated; approaching → tsHit with the same toi as 1.2.0 within 1e−6. |
| S81-5 no tunnelling regression | test_slice43 CCD-1..4 and test_slice13 RCCD-1..10 unchanged and green; plus a capsule and a rounded hull spinning into a 1 cm wall at 60 m/s: 0 tunnelled. |
| S81-6 bench | `nimble bench` completes every scene in both precisions with `--validate-hashes`; record `ccd_small_bullets` (scratch: f32 0.0710 ms, f64 0.0935 ms median). Then measure S79-7 as OQ-S79-10 asks. |
| S81-7 determinism | serial = stepParallel at 1/4/8 workers for S81-1 base and S81-3 (closes OQ-S78-8 by adding 8 workers to S78-9 as well); SIMD restitution = scalar restitution bit-identical on the S81-1 base. 0 steady-state allocations unchanged. |
| S81-8 references | Every changed golden hash/trace listed in the build note with old → new and the reason (restitution or CCD); for each changed scene, an independent check: single-bounce h1/h0 = e² within 2 % (Note 013 measured 0.985 at e = 1), energy non-increase, and serial = parallel. Do not replace references without that. |
| S81-9 suite | `publish.sh run-locked -- nimble test` green; `nimble verify_pkg` green; `nimble bench_allocs` unchanged. |

## Reference changes seen on the scratch copy (complete run)
Scratch tree `/tmp/np-c320-exp` (anchor fix + coreAxisRadius), `publish.sh run-locked -- bash -c 'cd /tmp/np-c320-exp && nimble test'`, log `build/c320/exp_fullsuite.log`: **run_tests: wall 1739.8 s, files 135, [OK] 1234, failures 6.**
- **Real reference change (1 scene, 2 files):** the **f32 `fracture` golden scene** digest `8D5D196D86219532/54C95EA451542F0B` → `D21D6C1B0A1446BE/3A2F222B0A0BCA00` (serial = parallel = new value). Fails S67-9 in `test_slice67_nonfinite_validation32` (npStrict, npSkipReported, npLegacyOff) and S68-8 in `test_slice68_two_way_coupling32` (golden 19/20). Every f64 file and every other golden scene, trace and goldenBox is unchanged. S81-8 applies to this one scene: check energy non-increase, serial = parallel, and that the difference comes from a restitution contact (trace which contact first diverges) before updating it.
- **Scratch-copy artefacts (4 files, not caused by the fix):** `test_slice71_test_throughput` T71-3 and `test_slice77_suite_throughput` T77-3 (`removeFile: Is a directory … engine/src/cg`), `test_slice39_packaging_and_dedup` (src/cg must be a symlink to ../cg), `test_slice47_shadow_dedup_wave2` (shadow markers found because the copied src/cg duplicates cg/). All come from copying `src/cg` as a directory with `cp -rL`. In the real tree src/cg stays the tracked symlink.

## Build order (cycle 323)
1. Re-run the Cartograph search (rotational CCD, restitution, TOI). Bump universal-rotational-ccd3d-nim to 1.3.0 with S81-4 tests; validate; check in locally (`--no-publish`); reinstall into `cg/`.
2. Apply the restitution anchor change and the engine `coreAxisRadius` overloads (patch file is the reference; drop debug blocks).
3. Add `tests/test_slice81_restitution_ccd.nim` / `test_slice81_restitution_ccd32.nim` (S81-1..3, 5, 7), keep each file under ~60 s.
4. Update references only per S81-8; record each.
5. `nimble bench` (S81-6), then full suite via run-locked, `verify_pkg`, `bench_allocs`.
6. If it can't finish in one wake: WIP on branch `slice81-wip`, leave `cycle` at 323 (as Slices 79/80 did).
