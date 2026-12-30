# Note 303 — Cycle 302 (Slot 2): Slice 76 SPEC FREEZE — pressure-field (hydroelastic) compliant contact

Track: Build Slice 76 (even, creative). Build at Cycle 303. Builds on Notes 301 and 302.

## 1. Quadrature choice (measured this cycle)
Prototype `vault/prototypes/cycle302/quadrature_error.py`, worst relative error over 4 depths per shape, against the Note 302 closed forms:

| N | sphere, midpoint in s | sphere, midpoint in ρ (exact annulus areas) | box, uniform N×N grid |
| --- | --- | --- | --- |
| 4 | 3.12e-2 | 7.81e-3 | 1.67e-1 |
| 8 | 7.81e-3 | 1.95e-3 | 1.07e-1 |
| 16 | 1.95e-3 | 4.88e-4 | 1.11e-2 |
| 32 | 4.88e-4 | 1.22e-4 | 1.01e-2 |
| 64 | 1.22e-4 | 3.05e-5 | 1.01e-2 |

Decisions:
- **Sphere: ρ-annulus rule, default N = 16** (O(N⁻²), 4.9e-4). In ρ = √(s² + c₀²), each annulus has exact area π(ρ₁² − ρ₀²) and the pressure is linear in ρ, so the only error is the midpoint value.
- **Box: no grid.** A grid stalls at about 1e-2 when d is far below the cell size, because the pressure band is d wide. Instead the box interior is split exactly into its **6 face cells**, the convex regions where one face is nearest, bounded by the 45° medial planes. Inside a cell, dist_to_boundary is linear, so pressure is linear. Clip the contact polygon against each cell. Force = area × p(centroid), which is exact. Moment comes from fan triangulation with the edge-midpoint rule, exact for quadratic integrands. Expected error is round-off.

## 2. Module API (generic T: SomeFloat, 3D)
`src/nim_physics/collision/pressure_field.nim` (pure geometry/maths, extraction target):
- `PressureFieldKind = enum pfSphere, pfBox`
- `func spherePressure[T](E, r: T; xLocal: Vec3[T]): T` = E·max(0, 1 − |x|/r)
- `func boxPressure[T](E: T; half: Vec3[T]; xLocal: Vec3[T]): T` = E·max(0, dist_to_boundary)/min(half)
- `type PatchQuad[T] = object` with points (≤ 64), area weights, pressures p_i, effective normal gradients g_i, normal n, total force, centroid and moment about the centroid. Fixed-capacity arrays mean no allocation.
- `proc sphereVsPlanePatch[T](E, r: T; center: Vec3[T]; plane: Plane[T]; rings = 16; sectors = 8): PatchQuad[T]`
- `proc boxVsPlanePatch[T](E: T; half: Vec3[T]; pose: Transform[T]; plane: Plane[T]; clip: openArray[Vec3[T]] = []): PatchQuad[T]` (the optional clip polygon is a rigid box face)
- `proc sphereVsSpherePatch[T](E1, r1, c1, E2, r2, c2: …; rings = 16): PatchQuad[T]`: the equal-pressure surface is found by bisection per ring (12 iterations in f32, 30 in f64), and force uses projected area (Note 302 identity).
- Closed forms exported for tests: `sphereHalfspaceForce`, `boxFaceDownForce`, `equalSpherePairForce`.

World integration, `src/nim_physics/dynamics/world_hydroelastic.nim`:
- `type HydroMaterial*[T] = object`: modulus (Pa, > 0), dissipation (Hunt–Crossley d, s/m, ≥ 0), friction μ, rigid (bool), resolution (rings).
- `proc setHydroelastic*[T](w: var PhysicsWorld[T]; b: BodyHandle; m: HydroMaterial[T])`, `clearHydroelastic`, `hydroelastic(w, b): Option[HydroMaterial[T]]`, `hydroPatches(w): openArray[PatchInfo[T]]` (public contact events: force, centroid, area, max pressure).
- Pairs supported in v1: compliant {sphere, box} vs rigid {static plane, box face}, and compliant sphere vs compliant sphere. Other pairs where either body is hydroelastic fall back to the existing rigid point contact, recorded as `hydroFallback` count. Capsule, hull and compliant box–box are deferred (OQ-S76-7).
- **Solver rows:** each quadrature point becomes a compliant normal row, in the soft-constraint form of E. Catto, *Soft Constraints: Reinventing the Spring*, GDC 2011:
  - stiffness kᵢ = Aᵢ·gᵢ, with gᵢ = g₁g₂/(g₁ + g₂) for two compliant bodies and the compliant gᵢ alone when the other body is rigid
  - Hunt–Crossley linear damping cᵢ = d·pᵢAᵢ
  - equivalent penetration φᵢ = pᵢ/gᵢ
  - γ = 1/(h(cᵢ + h kᵢ)), β = h kᵢ/(cᵢ + h kᵢ), m_soft = 1/(J M⁻¹ Jᵀ + γ), bias = β φᵢ/h
  - impulse clamped ≥ 0, solved in the same TGS colour/island pass as rigid contacts
  - Unlike `computeSoftCoeffs` (mass-independent, Box2D v3), these coefficients are **physical** k and c. Gauss–Seidel over all rows of a patch then converges to implicit Euler of the summed springs.
- Friction: two tangent rows per patch, at the centroid, bounded by μ·Σλᵢ. Coulomb only in v1. `mindlinTangentialStep` from Cartograph was considered but rejected for v1 because it is an explicit DEM spring (OQ-S76-8).
- **OQ-S76-4/5 decision (first touch):** curved fields have zero stiffness at touch. While the bodies are separated with gap 0 < g < max(0, −vₙ)·h, emit one **speculative rigid row** at the nearest point, using the existing speculative path in `world.nim`. Once overlapping, only compliant rows. No geometric margin in v1.
- **OQ-S76-6 decision (saturation):** if penetration exceeds 0.5 × field depth (sphere r, box h_m), add one rigid non-penetration row at the deepest point alongside the compliant rows, increment `hydroSaturations`, and never fault. This keeps adversarial impacts from tunnelling.
- Snapshot: HydroMaterial is serialised in a new optional `HYDR` chunk. Old snapshots load unchanged.
- Determinism: patches are generated in pair order (sorted body ids). The fixed point counts keep serial = par(1) = par(4).

## 3. Gates (f64 and f32; all through `w.step()` unless marked kernel)
| Gate | Test | Bound f64 / f32 |
| --- | --- | --- |
| S76-1 (kernel) | sphere ρ-rule N = 16 vs closed form, d/r ∈ {0.002, 0.02, 0.2, 0.5} | ≤ 1e-3 / 2e-3 |
| | face-down box partition vs closed form (3 boxes × 3 depths) | ≤ 1e-9 / 1e-5 |
| | tilted box (5°, 15°, 30°) vs 1024² oracle grid restricted to the polygon | ≤ 2e-3 / 5e-3 |
| | equal sphere pair vs closed form; unequal pair vs bisection oracle (2000 rings) | ≤ 1e-3; ≤ 2e-3 |
| S76-2 | static rest depth, sphere and box, sweep E ∈ {1e4, 1e5, 1e6, 1e7, 1e8} × m ∈ {0.01, 1, 100} × dt ∈ {1/60, 1/240, 1/1000}, cases with d*/field ≤ 0.5 only (the rest go to S76-8), d = 10 s/m, settle 3 s | rel(d − d*) ≤ 5e-3 / 2e-2 |
| S76-3 | undamped drop from 0.1 m, dt = 1/240, rebound apex ratio | ∈ [0.95, 1.01] |
| | damped d = 20, impact speeds {0.5, 1, 2, 4} m/s: COR < 1 and strictly decreasing with speed | yes |
| S76-4 | box resting on a plane: FD rotation rate (Slice 75 `fdRate`) after 1 s | ≤ 1e-3 / 5e-3 rad/s |
| | kernel: tilt sweep 0–30° in 0.05° steps, largest moment jump ≤ 5 × median jump | yes |
| S76-5 | sphere pair Newton III, |F₁ + F₂|/|F| | ≤ 1e-12 / 1e-5 |
| | head-on free collision, linear momentum relative drift | ≤ 1e-10 / 1e-5 |
| S76-6 | box on incline, μ = 0.5: θ = 20° stick over 2 s; θ = 35° slide acceleration vs g(sin θ − μ cos θ) | ≤ 1e-3 m; ≤ 2 % / 3 % |
| S76-7 | determinism serial = par(1) = par(4) digest; ARC = ORC; bench `hydroelastic_stack` (10-box stack + 50 spheres) 0 allocs/step; snapshot round-trip bit-exact; `nimble install` + external import green | all |
| S76-8 (adversarial) | E × m extremes beyond d*/field 0.5, impact speeds up to 10 m/s, mass ratio 1:1000 stack, 3 dt values | no NaN, no escape below the plane, saturation counter > 0 where expected |
| S76-9 | worlds with no HydroMaterial: all existing reference traces/digests unchanged (full suite) | bit-exact |

Example: `examples/hydroelastic_grasp.nim` (two compliant box pads squeeze and lift a rigid box; prints patch force and area each 0.5 s). Tests: `tests/slice76_gates.nim` (shared), `test_slice76_kernel(32)`, `test_slice76_world(32)`, `test_slice76_sweep(32)`, `test_slice76_runtime`, and `.nims` files following the Slice 75 pattern. Keep `test_slice69_test_budget` within budget.

## 4. Cartograph
Re-searched `.cartograph/library/universal`: still no pressure-field widget.
- Reuse `universal-curve-validation-nim` (`initReferenceCurve`/`validateAgainstCurve`) in S76-1 for the F(d) curves.
- Reuse `effectiveRadius` from `universal-hertz-mindlin-contact-nim` only in the trend report. Its `mindlinTangentialStep` was rejected for v1 (explicit spring).
- **Extract at build:** `universal-pressure-field-contact3d-nim` (pressure fields, face-cell partition, patch quadrature, sphere-pair bisection, closed forms), validated, checked in with `--no-publish`, imported by `src/nim_physics/collision/pressure_field.nim` from `cg/`.

## 5. Scope guard for the build wake
If the time budget runs short, ship S76-1, 2, 3, 5, 7 and 9 with sphere support plus face-down/tilted box vs plane. Then record box-on-rigid-box-face clipping and S76-6 as KNOWN UNMET with an OQ, never weakening the bounds above.

## Open questions
- **OQ-S76-7 (new):** capsule, convex hull and compliant box–box pairs (needs a general field-intersection routine).
- **OQ-S76-8 (new):** regularised (stick-slip-continuous) friction per point, compared with Drake's regularised friction.
- OQ-S76-4/5/6: decided for v1 (speculative row at first touch; saturation backstop). Revisit after S76-3/8 data.
