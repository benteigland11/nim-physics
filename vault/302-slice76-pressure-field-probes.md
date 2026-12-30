# Note 302 — Cycle 301 (Slot 1): Slice 76 probes — pressure-field closed forms verified; Drake box field confirmed

Track: Build Slice 76 (even, creative): pressure-field (hydroelastic) compliant contact. Builds on Note 301.
Prototype: `vault/prototypes/cycle301/pfc_closed_forms.py` (pure Python midpoint quadrature + bisection; run on 2026-12-30, numbers below are copied from its output).

## OQ-S76-1 — box pressure field: RESOLVED
Drake v1.22.0 `geometry/proximity/make_box_field.cc` (`MakeBoxPressureField`) sets, at every mesh vertex,
extent = −signed_distance / min_half_size, so **p = E · dist_to_boundary / min(hx, hy, hz)**. Drake's own TODO says it is not differentiable at points equally far from two or more faces, with an implicit rigid core on the medial axis. We adopt the same field analytically (no tet mesh), so we match Drake's model rather than its tessellation. Drake's `make_sphere_field.h` documents the sphere field as E·e(x), with extent 0 on the boundary and maximum E inside. Our analytic choice e = 1 − |x − c|/r is the linear form of that.

**Face-down box closed form (derived this cycle).** Box half-extents (a = hx, b = hy, hz), h_m = min(hx, hy, hz), pressed by depth d ≤ h_m into a rigid plane. The contact surface is the full 2a × 2b section, with p = E·min(d, a − |x|, b − |y|)/h_m. This gives

  F_box(d) = (4E/h_m) [ d(a − d)(b − d) + (a + b − 2d) d²/2 + d³/3 ],

with small-d stiffness F ≈ E·A·d/h_m (A = 4ab), so it is **linear in d**, unlike the sphere's d².

| E (Pa) | hx, hy, hz (m) | d (m) | closed (N) | numeric 1500² (N) | rel err |
| --- | --- | --- | --- | --- | --- |
| 1e6 | 0.1, 0.1, 0.1 | 0.01 | 3613.3333 | 3613.3345 | 3.3e-7 |
| 1e6 | 0.2, 0.1, 0.05 | 0.02 | 27413.333 | 27413.338 | 1.7e-7 |
| 1e5 | 0.3, 0.05, 0.2 | 0.04 | 2730.6667 | 2730.6688 | 7.8e-7 |

## Note 301 sphere–half-space closed form: VERIFIED
F(d) = πE d²(1 − 2d/(3r)) against 20,000-panel quadrature:

| E | r | d | closed (N) | numeric (N) | rel err |
| --- | --- | --- | --- | --- | --- |
| 1e6 | 0.05 | 0.001 | 3.0997048 | 3.0997048 | 1.2e-9 |
| 1e6 | 0.05 | 0.01 | 272.27136 | 272.27136 | 1.2e-9 |
| 1e5 | 0.1 | 0.05 | 523.59878 | 523.59878 | 1.2e-9 |
| 1e7 | 0.02 | 0.0199 | 4188.4771 | 4188.4771 | 1.2e-9 |

## OQ-S76-2 — compliant–compliant sphere pairs: PARTLY RESOLVED
Key identity: the axial net force is the integral of pressure over the surface's **projected** area, F = ∫ 2πs p(s) ds, where s is the radial coordinate on the equal-pressure surface z(s), found here by bisection. So quadrature needs only the projected disk, even when the surface is curved.
- Equal spheres (E = 1e6, r = 0.05): numeric 3.0997048 vs πE(d/2)²(1 − d/(3r)) 3.0997048 at d = 0.002; 73.303831 vs 73.303829 at d = 0.01. **Bisector closed form confirmed.**
- Unequal pairs: no closed form was found. Leading-order model (heuristic: series springs kᵢ = Eᵢ/rᵢ on the projected disk of effective radius R = r₁r₂/(r₁ + r₂)): F ≈ π · k₁k₂/(k₁ + k₂) · R · d². This reduces exactly to the equal case. Numeric/model ratio: 0.987 (1e6/0.05 vs 1e5/0.05, d = 0.002), 0.977 (1e6/0.05 vs 1e7/0.02), 0.969 (1e5/0.1 vs 1e6/0.03, d = 0.004), 0.972 (1e6/0.05 vs 1e6/0.02). **The gate uses the high-resolution numeric reference (bisection quadrature, which the build should reimplement in Nim as a test oracle), not the heuristic.** The heuristic is only an order-of-magnitude sanity bound (0.9 ≤ ratio ≤ 1.0 for d/r_min ≤ 0.15).
- Sphere–box: remains open. Reuse the box field above. When the box is rigid it reduces to sphere vs plane (closed form above) as long as the patch stays inside one face.

## Implications for the spec (Slot 2)
- Gate S76-1 tolerances: the quadrature in the build will be a polar/rectangular rule with N panels, not 20,000. Error vs N is set by the prototype (midpoint is O(N⁻²)); measure it in Nim at slot 2.
- Contact stiffness for the implicit solve is ∂F/∂d: sphere 2πE d(1 − d/r), which is **zero at first touch**, so at d = 0 the patch has no stiffness and the margin/speculative term (OQ-S76-4) carries the impact. Box E·A/h_m is finite at touch.
- Rest depth estimate for the sweep: sphere m = 1 kg, r = 0.05, E = 1e6 gives d* ≈ √(mg/(πE)) = 1.77e-3 m (d/r = 0.035). At E = 1e4 and m = 100 kg, d* ≈ 0.177 m > r, which **exceeds the field (sphere fully sunk)**. The sweep must clamp the E × m grid to d*/r ≤ 0.5, or assert graceful saturation.

## Cartograph (this cycle)
- `universal-hertz-mindlin-contact-nim` exports `hertzStiffness`, `normalForce`, `effectiveRadius`, `effectiveModulus`, `mindlinTangentialStep` and `alphaForRestitution`. Reuse `effectiveRadius` and `mindlinTangentialStep` (regularised tangential friction) per quadrature point. `normalForce` is Hertz d^{3/2} and is a trend comparison only.
- `universal-curve-validation-nim` (`initReferenceCurve`, `evalCurve`, `validateAgainstCurve`) runs the F(d) curve gate against the closed forms.
- Still no pressure-field widget, so the extraction candidate `universal-pressure-field-contact3d-nim` stands.

## Open questions
- OQ-S76-1: resolved. OQ-S76-2: equal pairs resolved; unequal pairs use a numeric oracle; sphere–box is open.
- **OQ-S76-5 (new):** zero stiffness at first touch for curved fields. Does the velocity-level step need Drake's margin, or does a speculative velocity bound suffice? Folds into OQ-S76-4.
- **OQ-S76-6 (new):** saturation behaviour when penetration exceeds the field (d > r or d > h_m): clamp, fall back to rigid contact, or fault?
