# Note 298 — Slice 75 probes: OQ-S73-5 root cause is the fsContain AABB clamp, not the fluid (Cycle 297, Slot 1, Odd Hardening Track)

**This note corrects Note 297.** Note 297 blamed the post-solve 6-DOF fluid kick for the resting-cube chatter. Four controlled probes show the dominant cause is `fsContain`, the translation-only AABB clamp that Slice 73 kept as a "fallback". In tanks with `fwContact` walls it fights the soft wall contacts on every step. All probes are in `prototypes/cycle297/`, built -d:release, with h = 1/32, dt = 1/60, substeps = 1, a 0.25 m cube at density ratio 2.0, the frozen tank 20×12×24 and the wide tank 32×32×24.

## 1. Held cube: the fluid torque in still water is small (H-D, OQ-S75-1)
`probe_s75_hd_held.nim` restores the cube's pose and zeroes its velocity before every step, so the post-fluid velocity change is the fluid kick alone.

| Case | kick max / mean (rad/s) | max \|fluid torque\| (N m) | max \|correction torque\| (N m) |
|---|---|---:|---:|
| f64 frozen, dropped (sloshing) | 0.0242 / 0.0177 | 0.4732 | 0.2232 |
| f64 frozen, placed (still water) | 0.0061 / 0.0033 | 0.1193 | 0.0023 |
| f64 wide, dropped | 0.0703 / 0.0415 | 1.3728 | 0.3718 |
| f64 wide, placed | 0.0054 / 0.0031 | 0.1049 | 0.0012 |
| f32 frozen, placed | 0.0066 / 0.0033 | 0.1290 | 0.0004 |

The spurious discretization torque on a motionless, aligned cube is about 0.1 N m, which is about 0.5 % of the 19 N m tipping moment (Note 297 §2). On a body that cannot move, the kicks stay 2–20× below the 0.16–0.45 rad/s that free cubes see. **H-D is not the main cause.**

## 2. A free cube chatters even with no water
- `probe_s75_free_placed.nim`: a cube placed at rest on the floor with no drop chatters from step 2, with |ω| 0.49–0.63 and finite-difference (FD) rotation 0.37–0.42 rad/s at 0.53 m depth. **With no liquid at all** (depth 0) it chatters at |ω| 0.56–0.71 and FD 0.55–0.69 rad/s, in both precisions and both tanks.
- `probe_s75_dry_control.nim`: the same cube in a plain world (no Eulerian fluid) on the identical tank-floor static box. With substeps 1, 4 and the default, a 1 cm initial gap, a thin floor, f64 and f32, |ω| and the FD rate are **exactly 0** and upZ = 1. The rigid contact solver is clean.
- `probe_s75_hook_isolation.nim` (f64, frozen tank): dry and **registered** for two-way coupling: max |ω| 0.6958, all of it pre-fluid; the fluid kick is exactly 0. Dry and **unregistered**: 0.0246. Wet and unregistered: 0.0246. So two-way registration with no liquid at all produces the chatter. In `fsWorldCore` the only registration-dependent work that runs with no liquid is `fsContain`, which runs before and after the fluid step on registered bodies.

## 3. Mechanism
`fsContain` (`world_free_surface.nim`) compares the body's AABB with the domain and, on any overshoot, shifts `deltaPos` by the full overshoot and zeroes the normal velocity. A cube resting on the `fwContact` floor sits in soft-contact equilibrium with a small penetration (the solver's slop), and any slight tilt puts its lowest corner below z = 0. The clamp then translates the whole body up by the corner's overshoot and kills its vertical velocity. The contact impulse acts at the corners and gravity acts at the COM, so the step-to-step corrections are asymmetric and the body rocks and yaws. This happens twice per step, so it repeats indefinitely. Unregistered bodies are never clamped, which is why they settle.

## 4. Confirmation: walls only, no clamp
`probe_s75_no_clamp.nim` sets `containBodies = false` and creates the same six wall boxes by hand, using Slice 73's `fsCreateWalls` geometry.

| Case (S73-2 drop) | max \|ω\| after settle | max FD rate (rad/s) | min upZ |
|---|---:|---:|---:|
| f64 frozen | 0.05370 | 0.00214 | 1.0000000 |
| f32 frozen | 0.00686 | 0.00000 | 1.0000000 |
| f64 wide | 0.06664 | 0.00302 | 0.9999999 |
| f32 wide | 0.02754 | 0.04143 | 1.0000000 |
| f64 frozen, dry | 0.01769 | 0.02636 | 1.0000000 |

Compared with the baseline (FD 0.35–0.47 rad/s, f32 upZ 0.98927), the real rotation falls by 100–200× in f64 and the cube stays level. The remaining f64 end-of-step |ω| (0.05–0.07) comes mostly with almost no motion (FD ≤ 0.003). That is the post-solve fluid velocity state of §1, which the Note 297 H-C predictor (the angular analogue of `fsPredict`) is designed to remove. f32 wide still has FD 0.041, just above the 3e-2 bound, so the predictor or a post-fluid contact pass may be needed there.

## 5. Revised Slice 75 plan (for the Cycle 298 spec freeze)
1. **Primary fix (F1):** in `wallMode = fwContact`, make `fsContain` a real escape fallback. Skip the clamp unless the AABB overshoot exceeds a tolerance τ = max(contact slop + linear slop margin, ½h), or the COM has left the domain. Keep the current behaviour for `fwClampOnly` so the Slice 70 bits are unchanged. The centring branch (body wider than the domain on an axis) also stays.
2. **Secondary (F2):** a 6-DOF predictor. Extend `fsPredict` to an angular term using the previous substep's measured angular kick, damped by the 1/(1+0.5q) added-mass factor, removed in `fsWorldCore` like `preDv`. Gate it on whether F1 alone meets |ω| ≤ 1e-2 / 3e-2. Re-check light bodies for added-mass instability (Förster, Wall & Ramm 2007).
3. **Escape coverage:** the S73-4 72-case wall sweep at 1, 5 and 20 m/s must still show no body leaving the tank once the clamp only catches escapes. The walls are thick (half-thickness max(2h, ½ max extent)), so contacts should hold. Record the clamp hit count (`stats.wallContacts`) per case. It should be 0 at rest and nonzero only in genuine escapes.
4. **Lazy wall creation:** walls appear during the first step's fluid hook, after the first rigid solve. A body starting on the floor has no floor during step 1. Measure whether creating the walls at `setEulerianFreeSurface` time, or at the start of the first step before the solve, changes S73 hashes. The Slice 73 rule that body-registration order must not change results still has to hold.

## 6. Gates (draft for Cycle 298)
- G1: S73-2 in both tanks and precisions: last 30 steps |ω| ≤ 1e-2 (f64) / 3e-2 (f32), **FD rotation rate ≤ the same bounds**, and upZ ≥ 0.9999 / 0.999. The f32 KNOWN-UNMET line becomes an assert.
- G2: dry resting control in a free-surface world (depth 0, registered): FD ≤ 3e-2 and upZ ≥ 0.9999, within a stated tolerance of the plain-world control (which is exactly 0).
- G3: no regression in the S73-3 Gilbert check (ρ = 0.5 capsizes, ρ = 0.85 stable), the S73-4 sweep (no escapes, sphere penetration bound), S70-5, or the S68 two-way suites. `fwClampOnly` hashes stay bit-identical. Serial, team and island runs stay equal.
- G4: adversarial sweep: cube and sphere × ratio {1.2, 2, 5, 10} × tank {frozen, wide} × h {1/16, 1/32} × {dropped, placed}. Settled FD within G1 bounds, no tipping, no escapes.
- G5: the H-D measurement as a regression check: held aligned cube in still water, fluid torque ≤ 0.25 N m (f64, about 2× the measured 0.12) — numbers from §1.

## 7. Cartograph
- Searched `.cartograph/library/universal` for an AABB-containment, tolerance-clamp or contact-slop widget: none exists. `fsContain` is engine-internal (it uses the arena and fluid state), so F1 is not a widget candidate.
- F2 could live with the coupling math: check `cg/universal_fluid_coupling3d_nim` and `cg/universal_rigid_face_coupling_nim` in Cycle 298 and decide whether the predictor belongs in a widget minor bump or stays in the engine.

## Open questions
- OQ-S75-1 **resolved** (§1): the discretization torque is real but small (≈0.1 N m) and not the cause.
- OQ-S75-2 **reframed:** a post-fluid contact pass (H-A) is now only a fallback, if F1+F2 miss the f32 wide FD bound.
- OQ-S75-3 (open): H-C/F2 stability for light bodies.
- OQ-S75-4 (new): wall creation timing (§5.4).
- OQ-S75-5 (new): choose the F1 tolerance τ and prove that the S73-4 sweep still has no escapes.
