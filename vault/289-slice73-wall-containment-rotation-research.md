# Note 289 — Slice 73 research: why free-rotating bodies break Slice 70 wall containment (OQ-S70-8) (Cycle 288, Slot 0, Odd Hardening Track)

Slice 73 is an odd (hardening) slice. Selected item: **Hardening backlog #10** (OQ-S70-8 and OQ-S70-9, unmet frozen Slice 70 gates). This wake covers OQ-S70-8. OQ-S70-9 (swept-volume missing cells) is next (Cycle 289).

## Probe (measured this wake)
`vault/prototypes/cycle288/probe_s70_8_rotation.nim` reruns the S70-5 free-rotation fixture (`make70(20,12,24,h=1/32)`, 0.25 m cube, pool 0.53 m, dt 1/60, f64, -d:release) and logs the body AABB extent, up-vector z, |ω| and wall-contact count each step.

| ratio | failure | AABB y extent at failure | tank y width | notes |
|---|---|---|---|---|
| 0.5 | step 117, `freeSurface.wall` | 0.3725 m (next step > 0.375) | 12h = **0.375 m** | |ω| grows from 0.36 (step 70) to 2.09 rad/s (step 108); upZ 0.996 → 0.487; no wall contact until step 116 |
| 2.0 | step 70, `freeSurface.wall` | 0.3741 m | 0.375 m | settles on the floor by step 30 (wallContacts 1), then |ω| 0.08 → 2.3 rad/s **while resting on the floor**; upZ → 0.498 |

The diagnostic is the `bb.hi[a] - bb.lo[a] > hi - lo` guard in `fsContain` (`world_free_surface.nim`): a tumbling 0.25 m cube has an AABB up to √3·0.25 = 0.433 m, wider than the 0.375 m tank. Translation-only containment then has no valid answer.

## Root causes (two separate ones)
1. **Ratio 0.5: the rotation is correct physics.** A homogeneous cube floats stably face-down only if ρ(1−ρ) < 1/6, i.e. ρ < 0.211325 or ρ > 0.788675 (metacentric height GM = a/(12ρ) − a(1−ρ)/2). Source: E. N. Gilbert, "How Things Float", *American Mathematical Monthly* 98(3), 1991, pp. 201–216. I checked the face-down condition against the PDF text this wake. So ratios 0.25 and 0.75 are stable (they pass), and 0.5 must capsize toward edge-down. The OQ-S70-8 hunch (voxel buoyancy correction torque) is **not needed** to explain 0.5. What is wrong is the wall model: the walls of a 0.375 m tank must stop the tumbling cube by contact *torque*, and `fsContain` can only translate the body and zero normal velocity.
2. **Ratio 2.0: unphysical spin-up on the floor.** A sinking cube resting flat on the floor should stay at rest. The floor is handled only by `fsContain` (position shift plus zeroing v·n, no friction, no angular impulse, no support points). Any small torque (pressure, the voxel correction `tq`, or the shift applied to the AABB rather than the contact point) is never resisted, so ω integrates freely. The buoyancy-correction torque is a suspected *source*. The missing contact response is why it is never cancelled. Cycle 289 should split the two by disabling `buoyancyCorrection` in the probe.

## Design options for the Slice 73 build
| Option | Description | Verdict |
|---|---|---|
| A. Fix the fixture | Widen the S70-5 tank | Rejected as the main fix: frozen gate and the engine bug stay. May add a wide-tank case *in addition*. |
| B. Generated static wall colliders | When `containBodies` is on, the world owns 6 static box bodies at the closed tank faces (thickness ≥ one body bound), so the normal narrowphase, the PGS solver (friction, angular impulse, warm start) and CCD handle walls. | Preferred candidate, but it reverses frozen decision D6 of Note 279 ("no generated colliders"). It needs snapshot and hash handling, filtering against non-fluid bodies (or a public opt-in), and exclusion from user-visible body counts. |
| C. Wall contacts injected into the solver | `fsContain` builds per-wall manifolds (convex support points plus face clipping via `universal-contact-manifold3d-nim` 1.1.0 `clipPolygonAgainstPlaneInto` and 4-point reduction) and feeds them to the existing contact solver as body-vs-static contacts before the velocity solve. | Strong alternative: no extra bodies, keeps D6. It needs a contact-injection hook in the solver. Cycle 289 checks whether one exists (terrain/heightfield path from Slice 9 is the model). |
| D. Keep the translation fallback | Retain `fsContain` as a last-resort clamp after B/C, and replace the "extent > width" throw with a contact-driven resolution. | Keep in every option. |

## Gates to freeze (draft)
- G1: S70-5 free rotation at ratio 0.5 and 2.0 complete 120 steps in the frozen 20×12×24 tank with every AABB inside walls ≤ 1e-4 h (the frozen gate). No `freeSurface.wall` rollback.
- G2: ratio 2.0 resting cube: after it touches the floor, |ω| ≤ 1e-2 rad/s and upZ ≥ 0.9999 (f64); the f32 bound is set from the probe.
- G3: capsizing sweep in a **wide** tank (≥ 0.6 m in every direction), ρ ∈ {0.15, 0.25, 0.5, 0.75, 0.85}: ρ outside (0.2113, 0.7887) stays face-up (upZ ≥ 0.99). ρ = 0.5 leaves face-up (upZ < 0.95 by step N). This is an external analytic check (Gilbert 1991).
- G4: adversarial wall sweep: cube, sphere and compound at 1, 5 and 20 m/s into each closed wall, both precisions, end to end through `step()`. Penetration ≤ 1e-4 h, no rollback, determinism S == T4.
- Keep S70-8 hashes (only scenes with a wall contact may change, and the slice records new hashes), 0 steady-state allocations, and the parallel suite time budget.

## Cartograph
- Searched `.cartograph/library/` (on disk: only `modeling-*` Python widgets plus the woodworking department; no physics department) and `cg/`. Candidates: `universal-contact-manifold3d-nim` 1.1.0 (face clipping, 4-point reduction; already imported by `tri_narrowphase` and `compound_narrowphase`), `universal-gjk-epa3d-nim` (support and penetration for generic convex shapes). No wall/half-space contact widget exists. If option C is built, the per-wall support-manifold generator is an extraction candidate (`universal-halfspace-manifold3d-nim`).

## Next wakes
- Cycle 289 (Slot 1): OQ-S70-9 swept-volume missing cells; split the ratio-2 spin-up source (buoyancyCorrection on/off); check for a solver contact-injection hook (option C vs B).
- Cycle 290 (Slot 2): freeze the API and gates.
