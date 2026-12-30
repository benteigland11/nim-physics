# Note 299 — Slice 75 spec freeze: escape-only tank clamp and 6-DOF fluid predictor (Cycle 298, Slot 2, Odd Hardening Track)

**Inputs:** Note 297 (diagnosis; corrected), Note 298 (root cause: the `fsContain` AABB clamp fights `fwContact` walls). **Target:** OQ-S73-5 (the frozen S73-2 |ω| gate and the f32 tilt), plus OQ-S75-5.

## 1. Prototype evidence (Cycle 298, this note)
I patched a copy of the engine source (`/tmp/c298/src`; **the repo `src/` is unchanged**) with an escape-only clamp. In `fwContact` mode with walls present, `fsContain` skips any axis whose AABB overshoot is ≤ τ, and skips the exact-touch velocity zeroing. Probes: `prototypes/cycle298/probe_s75_escape_only_clamp.nim` and `probe_s75_f1_f2.nim` (-d:release). S73-2: 0.25 m cube, ratio 2, h = 1/32, last 30 settled steps. FD is the finite-difference rotation rate from consecutive orientations.

| Variant | Tank | f64 \|ω\| / FD / min upZ | f32 \|ω\| / FD / min upZ |
|---|---|---|---|
| Slice 73 clamp | frozen | 0.56589 / 0.38783 / 0.9999669 | 0.66992 / 0.42657 / 0.9892723 |
| Slice 73 clamp | wide | 0.56214 / 0.46597 / 0.9999255 | 0.53094 / 0.34665 / 0.9999786 |
| F1, τ = 0.5h | frozen | 0.05370 / 0.00214 / 1.0000000 | 0.03359 / 0.00000 / 1.0000000 |
| F1, τ = 0.5h | wide | 0.05418 / 0.00227 / 1.0000000 | 0.01277 / 0.00000 / 1.0000000 |
| F1, τ = 1.0h | wide | 0.06664 / 0.00302 / 0.9999999 | 0.01277 / 0.00000 / 1.0000000 |
| F1 + F2 emulated, r = 1 | frozen | **0.00068** / 0.00112 / 1.0000000 | **0.00204** / 0.00000 / 0.9999999 |
| F1 + F2 emulated, r = 1 | wide | 0.02184 / 0.00316 / 1.0000000 | 0.03677 / 0.00000 / 1.0000000 |
| F1 + F2 emulated, r = 0.5 | frozen | 0.02601 / 0.00117 / 1.0000000 | 0.02642 / 0.00000 / 0.9999999 |
| F1 + F2 emulated, r = 0.5 | wide | 0.03766 / 0.01342 / 1.0000000 | 0.00919 / 0.00000 / 1.0000000 |

S73-4 sweep (f64, 72 cases: cube/sphere × 1/5/20 m/s × ratio 0.5/4 × 6 walls, 40 steps each):

| Variant | escapes | clamp hits | max sphere penetration | max COM outside the domain |
|---|---:|---:|---:|---:|
| Slice 73 clamp | 0 | — | 2.220e-16 m | 0 |
| F1 τ = 0.5h | 0 | 7 | 2.785e-03 m (0.0446h) | 0 |
| F1 τ = 1.0h | 0 | 2 | 2.785e-03 m | 0 |

What this shows:
- F1 removes the real chatter: FD ≤ 0.003 rad/s and upZ = 1 in every case.
- F1 + F2 meets the frozen S73-2 gate in the frozen tank in both precisions.
- The wide tank still misses on end-of-step |ω| (0.022 / 0.037) even though the body barely moves (FD ≤ 0.003). That residual is the non-steady fluid velocity state, so F3 below is held in reserve for it.
- Slice 73's 2.2e-16 m sphere penetration came from the clamp erasing contact penetration. With F1, wall penetration is the soft-contact solver's own penetration.

## 2. Frozen design
### F1 — escape-only containment in `fwContact` (OQ-S73-5 primary, OQ-S75-5)
- New `FreeSurfaceConfig` field `containToleranceCells*: T`, default **0.5**. In `fsContain`, when `wallMode == fwContact` and `hasWalls` and `containToleranceCells >= 0`:
  - for each non-periodic axis, overshoot ≤ τ = `containToleranceCells × h` means no position shift and no velocity zeroing;
  - overshoot > τ means the existing shift and zeroing (escape recovery) and `inc stats.wallContacts`;
  - the exact-touch velocity-zeroing branch is skipped.
- The centring branch (AABB wider than the domain) and the `fsMinWidth` fault are unchanged.
- `containToleranceCells < 0` restores Slice 73 exactly. `fwClampOnly` ignores the field and stays **bit-identical** to Slice 70/73.
- τ = 0.5h is chosen over 1.0h: it has the same chatter result in the frozen tank, smaller residual |ω| in the wide f64 tank (0.054 vs 0.067), and catches an escape sooner (7 vs 2 hits in the sweep, with no escapes either way).

### F2 — 6-DOF fluid predictor (angular `fsPredict`)
- Per two-way body, store `prevKickW: array[3, T]` in the free-surface body state: the world-frame angular velocity change applied by the fluid in the previous substep (post − `preVel`, measured in `fsWorldCore` after the fluid run).
- In `fsPredict`, for awake dynamic bodies with submerged volume > 0: add `dw = prevKickW × r` to `angVel` and record it as `preDw`, where r = 1/(1 + 0.5q) and q = ρ·V_sub·invMass is the same added-mass guard as the linear term. `fsWorldCore` subtracts `preDw` before the fluid run, exactly like `preDv`. The rollback path restores it.
- **Deviation note:** the emulation used r = 1. In the frozen scene q = 0.5, so r = 0.8. Record S73-2 |ω| at r = 0.8. If the frozen tank misses 1e-2 / 3e-2, try r = 1 for q ≤ 1 (heavy bodies) while keeping the guard for q > 1, and record which was used. Light-body stability (ρ ≤ 0.5) is gated below.
- Enabled by `angularPredictor*: bool`, default true, only in `fwContact` mode. False restores Slice 73 bits.
- `prevKickW` resets when a body sleeps, is (re)registered, is destroyed, or the fluid is disabled. It is included in the free-surface backup and restore.

### F3 — reserve: velocity-only post-fluid contact pass (OQ-S75-2)
Implement only if S75-1 still misses in the wide tank after F1 + F2. After `fsWorldCore` writes body velocities, run one velocity-only pass of normal and friction rows (no bias, no position change, existing warm impulses kept) over contacts that touch a two-way body. Serial order is the canonical contact order. If F3 also misses, record S73-2 wide as KNOWN UNMET with the measured value and a regression bound of 0.06 (f64) / 0.05 (f32). **Never loosen the 1e-2 / 3e-2 gate.**

### Out of scope (recorded)
- OQ-S75-4 (walls created lazily after the first rigid solve): unchanged in Slice 75. It does not affect S73-2, where the cube starts in free fall.
- OQ-S73-3/6/7/8: unchanged.

## 3. Module and API changes
- `fluid/eulerian_free_surface_types.nim`: `containToleranceCells` and `angularPredictor` on `FreeSurfaceConfig` (defaults set in `defaultFreeSurfaceConfig`), plus `prevKickW`/`preDw` scratch on the free-surface body or two-way body.
- `dynamics/world_free_surface.nim`: `fsContain` (F1), `fsPredict` + `fsWorldCore` + the rollback path (F2), and F3 if needed.
- Validation: `setEulerianFreeSurface` rejects a non-finite `containToleranceCells` (`nfOutOfRange`) and accepts negative values as the legacy switch.
- Snapshots: Eulerian worlds are still refused (OQ-S73-8), so there is no chunk change. The snapshot tests must still pass unchanged.
- Docs: a README free-surface line on wall modes and tolerance.

## 4. Gates S75-1..9 (f64 / f32 unless noted)
| Gate | Scene | Pass |
|---|---|---|
| S75-1 | S73-2 frozen and wide | last 30 settled steps: \|ω\| ≤ 1e-2 / 3e-2 **and** FD ≤ 1e-2 / 3e-2, upZ ≥ 0.9999 / 0.999. The f32 KNOWN-UNMET tilt line becomes an assert. Any F3 fallback outcome follows §2 F3 exactly |
| S75-2 | dry control: free-surface world, depth 0, registered cube placed on the floor, 120 steps | FD ≤ 3e-2, upZ ≥ 0.9999, and `stats.wallContacts` = 0 after step 30 |
| S75-3 | escape coverage: S73-4 72 cases + 2-box compound | 0 escapes, no rollback, final COM inside. Sphere wall penetration ≤ 1.1 × the plain-world reference (same sphere, speed and mass on an identical static box, no fluid) + 1e-4 h. Record clamp hits per case |
| S75-4 | forced escape: `containToleranceCells = 0.5`, body teleported 2h outside a wall | recovered inside within 1 step, `wallContacts` > 0, no fault |
| S75-5 | adversarial: cube and sphere × ratio {1.2, 2, 5, 10} × tank {frozen, wide} × h {1/16, 1/32} × {dropped, placed} | settled FD ≤ 1e-2 / 3e-2, upZ ≥ 0.999, no escape, all finite |
| S75-6 | light bodies, F2 stability: ratio {0.2, 0.5, 0.8} floating cube/sphere, 180 steps | no velocity growth: max \|ω\| over steps 120–180 ≤ max over steps 60–120 × 1.5 + 1e-3, finite, volume ledger and divergence gates hold |
| S75-7 | regressions | S73-3 Gilbert (ρ 0.5 capsizes, 0.85 stable), S70-5, the S68 two-way suites and the Slice 70 compatibility scenes pass. `fwClampOnly` reference hashes are bit-identical. `containToleranceCells = -1` + `angularPredictor = false` reproduces the Slice 73 S73-2 numbers exactly (0.56589 / 0.66992) |
| S75-8 | determinism | serial == team == island (or their documented fallback) hashes over 120 frames, frozen tank. ARC == ORC digest |
| S75-9 | full suite | `publish.sh run-locked -- nimble test` green. The test-budget gate holds, and new tests fit the 90 s per-file worker budget (split f64/f32 executables as in Slice 74) |

Where any `fwContact` reference hash stored in earlier tests changes because F1/F2 change the physics, re-baseline only those hashes, list each one in the build note with the reason, and keep the `fwClampOnly` and legacy-switch hashes untouched.

## 5. Benchmarks and examples
- Add `examples/floating_cubes.nim` (covers part of OQ-S73-9): a resting heavy cube, a floating light cube and a capsizing ρ = 0.5 cube in one tank, printing upZ, |ω| and the clamp-hit count.
- Bench: add `free_surface_resting` (frozen tank, 120 steps, f32/f64, serial) to `bench_suite.nim`, with hash validation. **Run benchmarks only when no `run-locked` suite is running** (Note 297).

## 6. Cartograph
- Searched `.cartograph/library/universal` for containment, tolerance-clamp and predictor widgets: none. F1 and F2 depend on arena and fluid internals, so both stay in the engine.
- `cg/universal_fluid_coupling3d_nim` (momentum-conserving coupling; read at lines 404, 728 and 1730) and `cg/universal_rigid_face_coupling_nim` are unchanged: F2 sits outside their solve. Reuse continues: the existing engine wrappers (finite-check, fp-state-hash, bench-stats).
- Extraction candidate (only if it stays self-contained): a pure `aabbEscapeShift(lo, hi, boxLo, boxHi, tau)` helper is too small to justify a widget. The decision is recorded as **no extraction**.

## 7. Build order (Cycle 299)
1. F1 + config + validation → S75-2/3/4.
2. F2 → S75-1/6.
3. F3 only if needed.
4. S75-5/7/8, the example and the bench.
5. Full suite (S75-9), then the vault record.
