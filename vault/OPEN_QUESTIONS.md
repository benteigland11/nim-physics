# Open Research Questions

## Done: Cycle 119 (Slot 3) — Build Slice 30 (WSGGM Non-Gray Radiation, Anisotropic Scattering & Specular–Diffuse Enclosures)

Implemented and verified in `120-slice30-build-results.md` (`tests/test_slice30.nim`, 31/31 `nimble test` suites passing, `(0, 0)` steady-state allocs, bitwise-exact `S==T1==T4==T8==ARC==ORC==SSE2==AVX2`, Cartograph widgets `universal-rheology3d-nim` v1.11.0, `universal-view-factor3d-nim` v1.2.0, `universal-fluid-coupling3d-nim` v1.13.0 checked in).

## Done: Cycle 123 (Slot 3) — Build Slice 31 (Multi-Species NCG Condensation Suppression & Pressure-Driven Cavitation)

Implemented and verified in `124-slice31-build-results.md` (`tests/test_slice31_ncg_cavitation.nim`, 32/32 `nimble test` suites / 576 `[OK]` passing, `(0, 0)` steady-state allocs, bitwise-exact `S==T1==T4==T8==ARC==ORC==SSE2==AVX2`, Cartograph widgets `universal-rheology3d-nim` v1.12.0, `universal-pbf-fluid3d-nim` v1.13.0, `universal-fluid-coupling3d-nim` v1.14.0 checked in).

## Done: Cycle 127 (Slot 3) — Build Slice 32 (Luminous Soot/Particle-Cloud Spectral Coupling & Rough-Specular Microfacet Radiative Enclosures)

Implemented and verified in `128-slice32-build-results.md` (`tests/test_slice32_soot_microfacet.nim`, 33/33 `nimble test` suites / 578 `[OK]` passing, `(0, 0)` steady-state allocs, bitwise-exact `S==T1==T4==T8==ARC SSE2==ARC AVX2==ORC SSE2`, Cartograph widgets `universal-rheology3d-nim` v1.13.0, `universal-view-factor3d-nim` v1.3.0, `universal-pbf-fluid3d-nim` v1.14.0, `universal-fluid-coupling3d-nim` v1.15.0 checked in).

## Done: Cycle 131 (Slot 3) — Build Slice 33 (Cavitation Erosion, Far-Field Acoustic Probes & Anisotropic Fresnel Microfacets)

Implemented and verified in `132-slice33-build-results.md` (Cartograph widgets `universal-acoustic-probe3d-nim` v1.0.0 extracted; `universal-rheology3d-nim` v1.14.0, `universal-view-factor3d-nim` v1.4.0, `universal-pbf-fluid3d-nim` v1.15.0, `universal-fluid-coupling3d-nim` v1.16.0 checked in).

## In Progress: Cycles 132–135 (Build Slice 34 — Multi-Step Combustion, Soot Thermophoresis & Spectral Fresnel Selective Coatings)

- **Done: Cycle 132 (Slot 0) — Multi-Step Hydrocarbon–CO–CO₂ Combustion Kinetics & Talbot (1980) Soot Thermophoresis:** Answered in `133-multistep-combustion-and-soot-thermophoresis.md` and verified in `vault/prototypes/cycle132_multistep_comb_thermophoresis_proto.nim`.
- **Done: Cycle 133 (Slot 1) — Per-Band Spectral Complex Refractive Index $(\eta_b, k_b)$, Selective Coatings & Spectral Soot-Fouling Coupling:** Answered in `134-spectral-fresnel-selective-coatings.md` and verified in `vault/prototypes/cycle133_spectral_fresnel_selective_proto.nim`.
- **Done: Cycle 134 (Slot 2) — Build Slice 34 Pre-Flight Spec Freeze & Live Combined Prototype:** Frozen in `135-slice34-preflight.md` and verified live in `vault/prototypes/cycle134_slice34_preflight.nim` (caught 10 live-code integration traps, verified live Sinkhorn + unified Hottel Cholesky `maxWCE=5.262e-14` / `maxRec=0.0` / `maxIsoQ=0.0 W`, `(0, 0)` steady-state allocs ARC & ORC, bitwise `S==T1==T4==T8==ARC SSE2==ARC AVX2==ORC SSE2` hashes `0x93b48600d25b57fc` f64 / `0x8282cefca995eeb0` f32; Cartograph plan: upgrade `rheology3d` v1.15.0, `view-factor3d` v1.5.0, `pbf-fluid3d` v1.16.0, `fluid-coupling3d` v1.17.0).
- **Next: Cycle 135 (Slot 3) — Build Slice 34 Implementation & Verification.**

## Archive: Cycles 128–131 (Build Slice 33 Research Notes)

- **Done: Cycle 128 (Slot 0) — Cavitation Erosion Pit-Damage Accumulation & Far-Field Monopole Acoustic Probes:** Answered in `129-cavitation-erosion-and-acoustic-probes.md` and verified in `vault/prototypes/cycle128_cavitation_erosion_acoustics.nim` (substep-resolved Keller–Miksis $I_{\text{signed}}$/$E_{\text{ac}}$/$S_{\text{peak}}$ curing `1,130.6x` macro-$\Delta t$ aliasing & `381x` RP overshoot; retarded-time linear-hat ISO 18405 hydrophone probes with exact ToF, $1/r$ peak, $+6.0206$ dB coherent vs $+3.0103$ dB incoherent gain; Schenke-conservative solid-angle projection including static walls + exact work-conserving Franc 2-stage incubation; `0 B` steady-state allocs, bitwise `ARC SSE2 == ARC AVX2 == ORC SSE2` hashes `0x44fbdf9d9767f6f9` / `0xadbda390f0467066`; Cartograph plan: upgrade `universal-rheology3d-nim` v1.14.0 & `universal-fluid-coupling3d-nim` v1.16.0, extract `universal-acoustic-probe3d-nim` v1.0.0).
- **Done: Cycle 129 (Slot 1) — Anisotropic Rough-Specular Microfacets ($\alpha_x \ne \alpha_y$) & Angle-Dependent Grazing Fresnel $F(\theta_i)$ Radiative Enclosures:** Answered in `130-anisotropic-fresnel-microfacet-enclosures.md` and verified in `vault/prototypes/cycle129_aniso_fresnel_microfacets.nim` (pole-safe anisotropic GGX/Beckmann Heitz micro-walk with 16:1 lobe stretching `32.90x`/`100.87x` & `0` cap hits, overflow-free dielectric/conductor/Schlick Fresnel matching Walsh/Stern to `7.91e-16` & `k=0` continuity `2.22e-16`, patch-anchored tangent frames curing `1.596e-01` Duff-ONB rotation error to `1.110e-16`, Kirchhoff emission `w0 = 1 - fWalk0` curing `24.08%` naive-Lambertian reciprocity loss & `28.62%` smooth-`c` Sinkhorn distortion on rough cavity-trapping surfaces, exact reuse of Weighted Sinkhorn–Knopp & SPD Hottel–Gebhart Cholesky with `maxWCE=5.218e-14`/`maxRec=0.0`/`maxIsoQ=0.0 W`, `0 B` steady-state allocs, bitwise `ARC SSE2 == ARC AVX2 == ORC SSE2` hashes `0x291ebc7d676c7d02` / `0xb02441c6a1911bb7`; Cartograph plan: upgrade `universal-view-factor3d-nim` v1.3.0 -> v1.4.0).
- **Done: Cycle 130 (Slot 2) — Build Slice 33 Pre-Flight Spec Freeze & Live Combined Prototype:** Frozen in `131-slice33-preflight.md` and verified live in `vault/prototypes/cycle130_slice33_preflight.nim` (caught 11 live-code integration traps including multi-step `max(r0, rMax)` collapse reservoir cutting $8\times \Delta t$ `E_ac` error from `3.908e-02` to `8.202e-10`, participating WSGGM + soot + mixed Constant/Fresnel `cEff` post-pass normalization at `maxWce=4.041e-14` / `maxIsoQ=1.439e-09 W` / `rot37Diff=1.665e-16`, `0 B` steady-state allocs, bitwise `S==T4==T8==ARC SSE2==ARC AVX2==ORC SSE2` hash `0x0ba95df7ea8eaa2b`; Cartograph plan: extract `universal-acoustic-probe3d-nim` v1.0.0 and upgrade `rheology3d` v1.14.0, `view-factor3d` v1.4.0, `pbf-fluid3d` v1.15.0, `fluid-coupling3d` v1.16.0).

## Open: Cycles 136+ (Future Slice Candidates)

1. **Bubble-Cloud Acoustic Attenuation & Multi-Bubble Secondary Bjerknes Coupling:** Model sound-speed dispersion and acoustic attenuation through dense bubbly clouds ($\alpha_v > 10^{-3}$) alongside secondary Bjerknes inter-bubble forces.


Prioritized queue mapped onto the hourly 3:1 loop (`slot = cycle mod 4`; slots 0–2 research, slot 3 build).

## Done: Cycle 1 (Slot 1) — Symplectic integrators & rotational kinematics

Answered in `002-integrators-and-rotational-dynamics.md`; Build Slice 2 spec ready.

## Done: Cycle 2 (Slot 2) — Collision & broadphase architecture

Answered in `003-collision-and-broadphase.md`; Build Slice 3 spec ready.

## Done: Cycle 3 (Slot 3) — Build Slice 1

Implemented Layer 0 math (`src/nim_physics/math/{scalar,vec3,mat3,quat,transform,aabb,inertia}.nim`), verified all §10 invariants across float32/float64 under `--mm:arc` and `--mm:orc`, and extracted `universal-quat3d-nim` and `universal-aabb3d-nim` to Cartograph. Recorded in `004-slice1-build-results.md`.

## Done: Cycle 4 (Slot 0) — Rigid body storage & memory layout

Answered in `005-rigid-body-storage-and-memory-layout.md` (generational 64-bit handles, Box2D-v3-style 3-tier hot/cold split, Nim 2.4.4 ARC empirical benchmark showing Hot/Cold AoS beats both Fat AoS and full SoA).

## Done: Cycle 5 (Slot 1) — Constraint solver architecture & speculative contacts

Answered in `006-constraint-solver-architecture.md` (`TGS_Soft` / Soft Step with per-substep warm starting, Ross Nordby mass-independent soft constraints, `deltaPos` precision, isotropic 2D Coulomb disk friction, speculative contacts default + opt-in linear-cast CCD; empirically benchmarked in Nim 2.4.4 ARC against PGS+Baumgarte, PGS+NGS, and XPBD).

## Done: Cycle 6 (Slot 2) — Determinism & Build Slice 2 Pre-Flight

Answered in `007-determinism-and-slice2-preflight.md` (Box2D v3 / Jolt / Rapier determinism synthesis, empirical Nim 2.4.4 + GCC 14.2.0 FMA contraction test proving `-ffp-contract=off` yields bitwise identity across Debug/Release/Danger/`-march=native`, canonical FNV-1a float state hashing, and finalized Build Slice 2 pre-flight checklist).

## Done: Cycle 7 (Slot 3) — Build Slice 2

Implemented Layer 1 (`config.nims`, `src/nim_physics/{determinism,integrators,rotation_dynamics}.nim`, `tests/test_integrators_and_rotation.nim`), verified all I-1..I-5, R-1..R-7, D-1..D-3 invariants across f32/f64/ARC/ORC and bitwise Debug/Release/`-march=native` equality, and extracted `universal-fp-state-hash-nim`, `universal-symplectic-integrators-nim`, and `universal-rigid-rotation-nim` to Cartograph. Recorded in `008-slice2-build-results.md`.

## Done: Cycle 8 (Slot 0) — Islands, sleeping & graph-colored SIMD batches

Answered in `009-islands-sleeping-and-graph-coloring.md` (Union-Find vs Box2D v3 persistent islands, Jolt 3-point bounding-sphere per-island sleeping, Box2D v3 24-color bitmask graph coloring with static-last priority, and Nim 2.4.4 ARC empirical benchmarks showing naive `array[4, T]` auto-vec is slower than scalar-colored while proving `0.000e+00` bitwise equivalence).

## Done: Cycle 9 (Slot 1) — Soft bodies (XPBD), two-way rigid–soft coupling & force fields

Answered in `010-soft-bodies-xpbd-and-fields.md` (Small Steps XPBD vs multi-iteration, local-origin `deltaPos` precision at `1e6 m`, signed tet volume vs Jolt's unsigned inversion explosion, Stable Neo-Hookean, dihedral bending + LRA, Müller 2020 two-way rigid–soft coupling, conservative vs non-conservative force fields).

## Done: Cycle 10 (Slot 2) — Build Slice 3 Pre-Flight (Collision & Broadphase)

Answered in `011-collision-slice3-preflight.md` (Catto 2025 single-descent greedy SAH + local SAH rotations, empirical Nim 2.4.4 EPA `float64` polytope promotion & local-origin shift benchmark achieving 800/800 convergence, finalized `src/nim_physics/collision/` API & C-1..C-9 tolerances, Cartograph search & extraction plan).

## Done: Cycle 11 (Slot 3) — Build Slice 3

Implemented Layer 2 (`src/nim_physics/collision/{shapes,broadphase,manifold,gjk_epa,analytic}.nim`, `tests/test_collision.nim`), verified C-1..C-9 across f32/f64/ARC/ORC/Release/`-march=native`, and extracted `universal-dynamic-bvh3d-nim`, `universal-gjk-epa3d-nim`, and `universal-contact-manifold3d-nim` to Cartograph. Recorded in `012-slice3-build-results.md`.

## Done: Cycle 12 (Slot 0) — Contact Cache, Tangent Re-Projection, Isotropic Friction & TGS_Soft Restitution

Answered in `013-contact-cache-friction-and-restitution.md` (double-buffered sorted-merge contact cache 6.71× faster than Table+sort, Duff 2017 ONB equator-flip fix via world-space tangent impulse re-projection, 2×2 block + 2D Coulomb disk friction eliminating -29.6% / 11.6° box-clamp error, and single-shot rigid-mass restitution in `TGS_Soft`).

## Done: Cycle 13 (Slot 1) — Raycast, Convex-Sweep (Linear-Cast CCD) & Core Joints in TGS_Soft

Answered in `014-raycast-sweep-ccd-and-core-joints.md` (IEEE-754 safe + Ize 2013 watertight ray–AABB slab test, ordered closest-first BVH raycast & Minkowski-inflated sweep cutting node visits 2.27× with 0 mismatches, van den Bergen 2004 GJK-Raycast convergence profile & analytic fast-paths, and `TGS_Soft` Distance / 3×3 Ball-Socket / 5-DOF Hinge joints with per-substep anchor updates).

## Done: Cycle 14 (Slot 2) — Build Slice 4 Pre-Flight (Dynamics, Solver & Queries)

Answered in `015-dynamics-slice4-preflight.md` (end-to-end 3D `TGS_Soft` prototype against real Layer 0–2 modules; caught 4 critical integration traps including `iCoeff * normalImpulse` units, post-substep restitution placement, speculative warm-start gating, and dynamic speculative margin; finalized `collision/queries.nim` + `dynamics/*.nim` API spec, calibrated `DYN-1..DYN-10` / `Q-1..Q-3` / `J-1..J-3` tolerances, and Cartograph widget plan).

## Done: Cycle 15 (Slot 3) — Build Slice 4 Implementation
- **Cycle 15 (Slot 3):** Implement `collision/queries.nim` and `dynamics/{arena,islands,graph_color,sleeping,contact_cache,joints,solver,world}.nim`, verify `DYN-1..DYN-10`, `Q-1..Q-3`, `J-1..J-3` via `nimble test` across `float32`/`float64`/ARC/ORC/Release/`-march=native`, and extract 4 Cartograph widgets (`universal-gen-arena-nim`, `universal-union-find-nim`, `universal-graph-coloring-nim`, `universal-onb3d-nim`).

## Done: Cycle 16 (Slot 0) — Layer 5 mesh topology, Stable Neo-Hookean rest stability/inversion & XPBD cloth bending

Answered in `017-soft-mesh-topology-neohookean-bending.md`. Build Slice 5 chosen as Layer 5 Soft Bodies (parallel dispatch deferred as performance-only). Findings: `γ = 1 + μ/λ` mandatory (γ = 1 collapses unloaded ν = 0.3 cube through inversion); SNH & signed volume recover inverted tets from −2·6V₀ where unsigned fails; ν ≤ 0.25 resting cubes collapse laterally on frictionless floors (prevented by friction or 10× E); isometric bending ~2.3× cheaper than dihedral with comparable drape; `acos` dihedral ill-conditioned near flat in f32.

## Done: Cycle 17 (Slot 1) — Two-way rigid–soft coupling, Coupled 2×2 SNH stability & self-collision broadphase

Answered in `018-soft-rigid-coupling-snh-coupled-and-self-collision.md`. Coupled 2×2 Block SNH eliminates Cycle 16's rest-state drift to machine epsilon (`5.4e-17 m` f64, `5.1e-8 m` f32); exact continuum proof shows `Ψ(0) - Ψ(I) = (λ - μ)/2 < 0` for `ν < 0.25` (root cause of low-ν collapse); verified analytic soft-vertex vs `ConvexShape` narrowphase, Müller 2020 / Jolt two-way coupling (`|dP| = 0`, `|dL| = 7.97e-17` single impulse), interleaved positional Coulomb friction on 20° ramp, and Flat 3D Spatial Hash (2.28×–3.09× faster than `DynamicBvh` for uniform-radius self-collision).

## Done: Cycle 18 (Slot 2) — Force fields, singularity-free dihedral bending & Build Slice 5 Pre-Flight

Answered in `019-fields-dihedral-and-slice5-preflight.md`. Singularity-free signed-`atan2` dihedral bending cuts `float32` flat-angle FD error by $3.4 \times 10^{13}\times$ (`8.678e-05` vs `2.971e+09`, `symErr = 0`, `|L| = 0`); diagnosed Cycle 16's `f32` isometric FD error as step-size cancellation (`f32` vs `f64` analytical grad `2.598e-08`); verified compile-time split `ConservativeField[T]` (`Yoshida4` 100 s `max|dE/E0| = 5.492e-07`) and `DissipativeField[T]` (quad-drag `relErr = 6.448e-11`, buoyancy `absErr = 0.0`); froze Build Slice 5 API, `S-1..S-9` tolerances, and Cartograph extraction plan.

## Plan: Cycle 19 (Slot 3 — Build Slice 5 Implementation)
- **Cycle 19 (Slot 3):** Implement `src/nim_physics/soft/{mesh,spatial_hash,constraints,soft_body,xpbd,coupling}.nim` and `src/nim_physics/fields/fields.nim`, verify `S-1..S-9` via `nimble test` across `float32`/`float64`/ARC/ORC/Release/`-march=native`, and extract 3 Cartograph widgets (`universal-spatial-hash3d-nim`, `universal-snh-xpbd-nim`, `universal-cloth-bending-nim`).

## Discovered in Cycle 0

- Existing `Vec3.normalize` overflows/underflows for extreme magnitudes and hides degenerate zero input — address in Slice 1 (note 001 §2.1).
- `epsilon` lives in `std/fenv`, not `std/math`, in Nim 2.4.4.
- Quaternion component order differs between engines (Jolt/Bullet/glam/glTF vector-first vs MuJoCo scalar-first) — relevant for any future MJCF import.

## Discovered in Cycle 1

- Build order: Slice 2 (integrators, rotation dynamics) depends on Slice 1 `Quat`/`Mat3`; cycle 3 builds Slice 1, cycle 7 should build Slice 2 unless collision (note 003) is judged more urgent.
- ~~Yoshida4 takes negative substeps: define how it may interact with force fields that have state (springs with damping, contacts) — likely forbid outside conservative fields.~~ — resolved in Cycle 9 (note 010 §6): force fields split into conservative vs velocity-dependent/dissipative; `Yoshida4` restricted to conservative fields.
- Does `gmImplicitEuler` with 2–3 Newton iterations materially reduce the |L| loss seen with 1 iteration (0.727 after 100 s)? Measure in Slice 2.
- Splitting mode with external torques and contacts: Strang half-kicks around the free flow — confirm order 2 and interaction with the velocity-level constraint solver.
- Buss 2000 higher-order rotation integrators: worth comparing against splitting for scientific mode later.

## Discovered in Cycle 2

- Build Slice 1 (Cycle 3) Cartograph extraction: `cartograph notes --language nim --domain universal` requires pure `func`, `std/` imports, no `echo`/`quit`/FFI/globals, and generic naming with zero widget-to-widget dependencies — design Slice 1 math modules cleanly so a self-contained widget (e.g. `universal-quat3d-nim` or `universal-aabb3d-nim`) extracts cleanly.
- ~~Convex-hull EPA horizon robustness in `float32`: evaluate whether promoting internal EPA polytope arithmetic to `float64` (even in `float32` worlds) eliminates coplanar horizon failures at negligible cost.~~ — resolved in Cycle 10 (note 011 §3): `float64` polytope promotion gives 17.8× mean / 65.1× max error reduction on thin slabs for +7–16% runtime, paired with mandatory local-origin shifting (6,774× gain at `10,000 m`) and strict CCW horizon winding.
- ~~Speculative contacts vs continuous collision detection (CCD / conservative advancement)~~ — resolved in Cycle 5 (note 006 §4): speculative contacts native in `TGS_Soft` by default, opt-in linear-cast CCD for extreme speeds.

## Discovered in Cycle 3 (Build Slice 1)

- Nim generic early-binding collision: when module name matches a constructor proc name (e.g. module `vec3` and `func vec3*`), calling `vec3[T](...)` inside a generic proc resolves to the module symbol (`void`). Always rely on argument type inference (`vec3(T(1), ...)`) in generic code.
- In `M-A6` (AABB surface area under translation), shifting thin random boxes by `|shift| >> extent` causes subtraction cancellation in `(max+s)-(min+s)` (~9u error). Broadphase code should store/update fat AABBs cleanly and avoid unnecessary origin shifts.

## Discovered in Cycle 4

- Nim 2.4.4 ARC/GCC 14.2.0 empirical result: full SoA (`seq[T]` per component) was 0.52x–0.82x slower than Fat AoS on both streaming integration and random PGS sweeps due to 4x cache-line fanout on random access and `seq` pointer aliasing; Hot/Cold Split AoS (`BodyState[T]` <= 64 B in f32) won every test (1.10x–2.18x over Fat AoS).
- Future SIMD belongs in graph-colored wide constraint batches (gather/solve/scatter into `Vec3W`), not global SoA body storage (Box2D v3 model).
- Cartograph extraction candidate for Layer 3: `universal-gen-arena-nim` (generic generational handle arena + dense swap-remove sparse set).

## Discovered in Cycle 5

- Per-substep warm-starting trap in `TGS_Soft`: caching full-step accumulated impulse across 4 substeps and warm-starting substep 0 without scaling by `1/substeps` injects 4× excess impulse (`KE = 1.46e-2 J` jitter); warm-starting per-substep impulse drops resting `KE` to `5.94e-29 J` (`float64`).
- `PGS+Baumgarte` blew up on the 100:1 heavy-on-light stack (`KE = 1.06e+03 J`), whereas `TGS_Soft` (4 substeps, 60 Hz, $zeta=1.0$) held `maxPen = 6.97 mm` and `KE = 7.96e-15 J` with zero separate NGS position solver.
- Cartograph extraction candidates for Layer 4: `universal-onb3d-nim` (Duff et al. 2017 branchless ONB) and `universal-soft-constraint-nim`.

## Discovered in Cycle 6

- On Nim 2.4.4 + GCC 14.2.0 (x86-64), `-d:release --passC:"-march=native"` silently contracts `a*b + c` into FMA and diverges bitwise from Debug/Release; adding `--passC:"-ffp-contract=off"` restores 100% bitwise equality across Debug, `-d:release`, `-d:danger`, and `-march=native` for both `float32` and `float64`.
- Cross-platform bitwise determinism (Tier 2) will eventually need pure-Nim `sin`/`cos`/`atan2`/`acos` behind `math/scalar.nim` (`sqrt` is already IEEE-754 exact across platforms).

## Discovered in Cycle 8

- Nim 2.4.4 + GCC 14.2.0 does not profitably auto-vectorize naive `array[4, T]` gather-solve-scatter constraint kernels (0.73×–0.84× in f32, 0.22×–0.77× in f64 on baseline SSE2), independently reproducing Erin Catto's Box2D v3 finding; future SIMD batching must use explicit SSE2/AVX2/NEON intrinsics on full 3D 4-point contact manifolds.
- Dynamic–static constraints should be colored into reserved high-index priority colors (`20..22` out of `24`) so ground/wall contacts solve last in Gauss-Seidel order, reducing floor push-through.
- Cartograph extraction candidates for Layer 3: `universal-union-find-nim` and `universal-graph-coloring-nim`.

## Discovered in Cycle 9

- Jolt's `SoftBodyMotionProperties::ApplyVolumeConstraints` uses unsigned `abs(6V) - 6V0` without a gradient sign: empirical Nim 2.4.4 tests show it traps inverted tets at `-1.0 * 6V0` and explodes to `-2.64e+13` at `-1.2 * 6V0`. Signed `6V - 6V0` (and Stable Neo-Hookean) recovers cleanly to `+1.0000` from all collapsed/inverted states.
- Local-origin `deltaPos` vertex storage is mandatory for `float32` soft bodies at large world offsets (`1e6 m`: absolute coords lose 4 orders of magnitude in velocity accuracy, `3.983e-01 m/s` vs `3.120e-05 m/s`).
- Cartograph extraction candidates for Layer 5: `universal-xpbd-constraints-nim` and `universal-force-fields-nim`.

## Discovered in Cycle 10 (Build Slice 3 Pre-Flight)

- EPA `float64` polytope promotion alone does not protect `float32` shapes far from the origin (`10,000 m` still loses `4.79e-4 m` if support points are formed in world coords); local-origin shifting (`centerA = 0`) is mandatory and restores `7.07e-8 m` mean accuracy.
- Flipping new EPA horizon face normals via `if dot(n, v0) < 0` corrupts grazing-contact hulls (`maxErr = 1.82 m`); EPA must seed strictly from GJK's origin-containing simplex, orient initial tet faces outward from the interior centroid, and preserve CCW horizon winding `(u, v, w)`.
- Cartograph extraction targets for Build Slice 3 (Cycle 11): `universal-dynamic-bvh3d-nim`, `universal-gjk-epa3d-nim`, and stretch `universal-contact-manifold3d-nim`.

## Discovered in Cycle 11 (Build Slice 3)

- Layer 2 (`collision/`) is complete and bitwise-deterministic across ARC/ORC/Release/`-march=native`.
- Next major milestone for Cycles 12–15: **Build Slice 4 (Layer 3 Rigid Body World & TGS_Soft Constraint Solver)** — combine Hot/Cold Split AoS storage (Note 005), TGS_Soft mass-independent soft constraints + speculative contacts (Note 006), and islands/sleeping/graph-coloring (Note 009) with Layer 2's `DynamicBvh` and `ContactManifold`.
- Remaining open questions to research in Cycles 12–14 before Build Slice 4:
  - Raycast & convex-sweep (linear-cast CCD) queries on `DynamicBvh` + GJK conservative advancement.
  - Persistent contact-manifold warm-start cache (`BodyPair -> ContactManifold[T]` keyed by `featureId`, impulse transfer + stale contact eviction).
  - Exact Build Slice 4 module layout, TGS_Soft resting-stack / restitution / friction / mass-ratio invariant tolerances, and Cartograph widget plan (`universal-gen-arena-nim`, `universal-union-find-nim`, `universal-graph-coloring-nim`).

## Discovered in Cycle 12

- Duff et al. (2017) branchless ONB flips `t1`/`t2` across `n.z = 0` (`dot(t1Old, t1New) = -0.9231`): raw scalar tangent warm-starting injects an `8.00 N·s` reversal error on a `4.08 N·s` impulse; world-space tangent re-projection eliminates it (`6.28e-16 N·s` on 5° tilt).
- Independent 1D tangent box clamping causes `-29.62%` stopping-distance error at 45° and `11.61°` trajectory curvature at 30°; coupled 2D Coulomb disk clamping achieves `0.000°` path deviation across all azimuths.
- Soft-bias restitution inside `TGS_Soft` loses >50% of rebound height (`e = 1.0 -> h1/h0 = 0.463`); single-shot rigid-mass restitution gated by `vn0 < -1.0 m/s` hits `0.985` while resting stacks settle to `1.19e-27 J`.
- Double-buffered sorted-merge contact cache is 6.71× faster than `Table` + canonical re-order on 5,000 active pairs (`0.0645 ms/frame`) with guaranteed 0-bit determinism.

## Discovered in Cycle 13

- Naive `invDir = 1 / dir` ray–AABB slab tests miss 100/100 axis-aligned face rays (`dir.i == 0, orig.i == b.min.i`) due to `0 * Inf = NaN`; explicit `d == 0` handling + Ize (2013) `1 + 2*gamma_3` padding hits 100% with 0 misses across 20,000 shared-edge seam rays.
- van den Bergen (2004) GJK-Raycast converges in 6 iterations (0.000e+00 error) on box–box polytopes, but creeps to 34–61 iterations on smoothly curved sphere–sphere sweeps under `eps^2` stopping; analytic sphere/capsule fast-paths + `distTol = 1e-4 m` cut curved iterations to 13–21.
- Freezing joint anchors `r_A, r_B` across `TGS_Soft` substeps causes a 688% energy blow-up on a simple pendulum (`|ΔE/E| = 6.876`); recomputing `r_A, r_B` per substep cuts drift 3.2× and bounds energy error to `0.084–0.095`.
- Coupled 3×3 block solve for Ball-Socket/Hinge linear DOFs is both 1.80× tighter in drift (50:1 mass ratio) and 1.31–1.40× faster than 3 sequential 1D scalar rows.
- Cartograph extraction candidates for Cycle 15: `universal-ray-aabb-nim` / `universal-gjk-raycast3d-nim` and `universal-soft-joints3d-nim`.

## Discovered in Cycle 14

- Optional scientific-mode per-substep lever-arm refresh (`rA = midCur - (posA + deltaPosA)` inside `solveContacts`) to reduce free-space 3D off-center collision `|ΔL|` from `~4.8e-2` down to machine epsilon when exact angular momentum conservation during penetration is required.

## Discovered in Cycle 15 (Build Slice 4)

- Speculative-contact restitution pre-impact velocity: when `speculativeMargin > 0` with velocity-scaled `pairSpec`, `vn0` is sampled before the final frame's gravity acceleration; evaluate predicting impact speed or gating restitution on `sep0 <= 0` so `e^2` bounce height is exact even with speculative contacts active.
- Parallelism & SIMD over `lastIslands` / `lastColors`: `PhysicsWorld` computes canonical islands and 24-color edge buckets each frame; benchmark multi-threaded island dispatch and wide-4 SIMD contact solving.
- Layer 5 Soft Bodies & Fields (Build Slice 5): finalize pre-flight spec for Small Steps XPBD cloth/tetrahedral meshes, Stable Neo-Hookean, two-way rigid–soft coupling, and force fields (building on Note 010).

## Discovered in Cycle 16

- Stable Neo-Hookean without the Smith rest-stability shift (`γ = 1`) shrinks an unloaded cube and at ν = 0.3 collapses through inversion (vol ratio −0.0446); `γ = 1 + μ/λ` keeps vol ratio ≥ 0.99898.
- Even stable SNH leaves residual rest motion after 1 s: up to 4.7e-4 m (f64) and 7.9e-3 m (f32) on a 1 m unloaded cube.
- Resting soft cubes with ν ≤ 0.25 on a frictionless floor collapse laterally to ~zero volume (ν = 0.2 half-width 0.0001 m); floor friction 0.5 or E = 1e6 prevents it; not cured by S = 80.
- `acos`-based dihedral bend gradients are ill-conditioned near flat in f32 (angle ≈ 3.1412 hinges); prefer signed `atan2`.
- Vertex-disjoint greedy coloring: cloth hinges 18 colors (408 and 3008 hinges), 5-tet n=4 mesh 34 colors.
- No Cartograph soft-body/XPBD/mesh widgets exist; `universal-graph-coloring-nim` only colors 2-endpoint edges (partial fit).

## Discovered in Cycle 17

- Coupled 2×2 Block SNH (Macklin & Müller 2021 §3.2) cancels sequential GS operator-splitting error identically at rest ($F = I$), reducing 1 s unloaded cube drift from `1.25e-4 m` to `5.4e-17 m` (f64) and `2.29e-3 m` to `5.1e-8 m` (f32) with identical 17-substep inversion recovery.
- Exact continuum SNH energy at $F = 0$ satisfies $\Psi(0) - \Psi(I) = (\lambda - \mu)/2$; for $\nu < 0.25$, $F = 0$ is strictly lower in energy than $F = I$, explaining Cycle 16's lateral collapse. Build Slice 5 must enforce $\nu \in [0.25, 0.499]$ (or clamp $\lambda_{\text{eff}} \ge \mu$) for SNH.
- Velocity-only friction on soft bodies creeps on inclined ramps; Müller (2020) §3.5 positional Coulomb friction requires 2 interleaved passes of SNH + normal projection per substep so upper-layer weight propagates into bottom-vertex normal penetration (`slideDist = 2.5 mm` at `μ = 0.5` vs `1.72 m` at `μ = 0.2` on a 20° ramp).
- Flat prefix-sum 3D Spatial Hash with timestamp deduplication (zero `Table` allocs) is 2.28×–3.09× faster than `DynamicBvh` for uniform-radius vertex self-collision ($N = 256\text{–}4096$, 100% exact pair match) and is a prime Cartograph widget candidate (`universal-spatial-hash3d-nim`).

## Done: Cycle 19 (Slot 3) — Build Slice 5

Implemented Layer 5 soft bodies (`src/nim_physics/soft/{mesh,spatial_hash,constraints,soft_body,xpbd,coupling}.nim`) and compile-time split 3D force fields (`src/nim_physics/fields/fields.nim`), verified all S-1..S-9 invariants across `float32`/`float64` and Debug/Release ARC/ORC (exact bitwise determinism), and extracted 3 validated Cartograph widgets (`universal-spatial-hash3d-nim`, `universal-snh-xpbd-nim`, `universal-cloth-bending-nim`). Recorded in `020-slice5-build-results.md`.

## Done: Cycles 20–22 (Slots 0–2) — Benchmark Suite, Deterministic Parallelism & Build Slice 6 Pre-Flight

Answered in `021-benchmark-suite-and-alloc-audit.md`, `022-deterministic-parallelism-and-hypergraph-coloring.md`, and `023-slice6-preflight-bench-parallel-spec.md`. Build Slice 6 spec, zero-alloc refactoring plan, PAR-1..5 / ALLOC-1..3 / BENCH-1..2 verification plan, and 3 Cartograph widget specs are finalized for Cycle 23.

## Post-Slice-6 Queue (Cycles 24–26 -> Build Slice 7)

1. ~~**Swept Thin-Shell / Cloth CCD:**~~ **Researched in Cycle 24 (`025-swept-thin-shell-cloth-ccd.md`)** — Capped-gap Additive CCD + fixed-stack Tight Inclusion oracle + `DynamicBvh3D` swept broadphase + momentum-conserving XPBD projection finalized for Build Slice 7 (`universal-thin-shell-ccd-nim`).
2. ~~**Wide-4 SIMD Constraint Kernels & Intra-Island Parallelism:**~~ **Researched in Cycle 25 (`026-wide-simd-and-intra-island-parallelism.md`)** — Explicit SSE2/AVX2 Wide-4 AoSoA `TGS_Soft` (3.00× f32, 2.10× f64) & SNH (1.51× f32) + intra-island graph-colored `ForkJoinPool` dispatch (7.65×–7.70× at T=8 on 1 giant island, 100% bitwise exact, 0 allocs/step) finalized for Build Slice 7 (`universal-simd4-nim`).

### Completed in Cycle 31 (`032-slice8-build-results.md`)
- All `S8-1..S8-8` gates and all 9 `nimble test` suites pass across `float32`/`float64`, Debug/Release, ARC/ORC, and `-d:useAvx2`.
- Cartograph widgets: created `universal-radix-sort64-nim` v1.0.0; upgraded `universal-fork-join-pool-nim` v1.2.0, `universal-dynamic-bvh3d-nim` v1.1.0, and `universal-gjk-epa3d-nim` v1.1.0.

## Next Queue (Cycles 32–34 -> Build Slice 9)

1. **Triangle-Mesh & Heightfield Static Terrain Collision (Layer 2 Midphase):** Static BVH triangle-mesh and heightfield shapes with internal-edge ghost-collision avoidance (Ericson / Jolt active-edge flags) and GJK/EPA + analytic sphere/capsule/box narrowphase.
2. **Articulated Multibody / Reduced-Coordinate Joints or Extended Joint Suite:** Prismatic (slider), fixed/weld, cone-twist/swing-twist ragdoll limits, and breakable joints in `TGS_Soft`.
3. **Residual Allocation Polish & Parallel Cloth CCD Benchmark:** Eliminate the remaining `0.60 allocs/step` in `rigid_ragdolls_8x6` and add multi-threaded `cloth_swept_ccd_par` (32×32 / 48×48) to `benchmarks/bench_suite.nim`.

## Done: Cycle 32 (Slot 0) — Static Triangle-Mesh Midphase, Watertight Ray–Triangle & Active Edges

Answered in `033-trimesh-bvh-midphase-and-active-edges.md`:
- Flat binned-SAH static BVH (`32 B` f32 / `56 B` f64 nodes, `B=12`, `maxLeafTris=4`) is **2.23×–3.14× faster** on AABB overlap queries than `DynamicBvh3D` (`205–370 ns/q` on 2k–50k tris, `exact = true`) at `20–24 B/tri` (`f32`).
- Woop–Benthin–Wald (2013) ray–triangle achieves **`0 / 100,000`** shared-edge seam misses (vs `3,863` f32 / `7,212` f64 for Möller–Trumbore) and is **faster** (`23.9 ns/pair` vs `31.1 ns/pair` in `f64`).
- Layering Jolt `ActiveEdges::FixNormal` + Terdiman/Jolt face-priority feature voiding eliminates ghost-collision launches (`2.985 m/s → 0.667 m/s = |g|dt`) and trailing-edge forward kicks (`Δvx: +0.0164 → +0.0001 m/s`, 19,900× cleaner than raw) while preserving 90° convex ledges.

## Done: Cycle 33 (Slot 1) — HeightField `O(1)` Midphase, Convex–Triangle Narrowphase & Ragdoll Alloc Audit

Answered in `034-heightfield-convex-tri-and-ragdoll-alloc-audit.md`:
- `HeightField[T]` uses **14.1×–19.7× less memory** (`2.02 B/tri` f32, `4.03 B/tri` f64) than `StaticBvh`, is **3.18×–7.89× faster** on `O(1)` AABB overlap (100% exact), **2.22×–2.72× faster** on 2D Amanatides–Woo DDA + Woop (2013) raycasts (`0/500` mismatches, `0/2,523` seam misses), and achieves **`0/7,938` mismatches** on analytical `O(1)` active edges at `0 B/tri` storage.
- Analytic Capsule–Tri parallel segment clipping yields stable **2-point** flat contacts; Box–Tri SAT+Clip is **2.71×–2.94× faster** than GJK+EPA (`334–353 ns` vs `956–980 ns`) while emitting full clipped face contacts; 15° normal-clustered 4-point reduction collapses 64 raw contacts on a 32-tri flat floor into **1 manifold (4 pts)** while preserving **2 manifolds (`dot=0.0000`)** in a 90° V-trough, all at **0 heap allocs**.
- `rigid_ragdolls_8x6` `0.60 allocs/step` diagnosed as 12 one-time `WorldScratch`/`ContactCache` first-impact growths at frame 24 (`deallocs=0`), plus latent `seq[seq[int32]]` shrink hazard in `islands.nim:127` and `world.nim:1325`; fixed by pre-reserving scratch buffers and monotonic high-water-marking.

## Done: Cycle 34 (Slot 2) — Build Slice 9 Pre-Flight Spec

Answered in `035-slice9-preflight.md`:
- Frozen exact APIs for `static_bvh.nim`, `heightfield.nim`, `tri_narrowphase.nim`, `PhysicsWorld` static terrain bodies (`createStaticTriMeshBody`, `createHeightFieldBody`), `reserveScratch`, and `cloth_swept_ccd_par` benchmark.
- Caught 6 live codebase integration traps before coding: `BodySim` `ColliderKind` + `destroyBody` swap-remove AABB, 28-28-8 `PairKey(lo, hi, clusterId)` + lexicographic cluster sorting, stride-4 parallel narrowphase + 1-to-1 `colorEdges` invariant, `ia < ib` terrain normal sign convention, `universal-contact-manifold3d-nim` v1.0.0 missing `*Into` procs, and `rigid_ragdolls_8x6` `reserveScratch` fix.
- Frozen `S9-1..S9-8` numerical invariant gates and Cartograph plan (upgrade `universal-contact-manifold3d-nim` -> v1.1.0; reuse `universal-gjk-epa3d-nim` v1.1.0 & `universal-aabb3d-nim`; extract `universal-static-bvh3d-nim` & `universal-heightfield3d-nim`).

## Done: Cycle 35 (Slot 3) — Build Slice 9

Completed in `036-slice9-build-results.md`:
- Implemented `static_bvh.nim`, `heightfield.nim`, `tri_narrowphase.nim`, and multi-manifold `PhysicsWorld` terrain integration (`ColliderKind`, 28-28-8 `PairKey`, stride-4 parallel narrowphase, `reserveScratch`, and latent `world.raycast` fixes).
- Verified 200/200 `nimble test` (10 suites), 14/14 Release ARC/ORC, and 66/66 `nimble bench_allocs` rows at `0.00 allocs/step` (including `rigid_ragdolls_8x6`, `terrain_heightfield_16b`, and `cloth_swept_ccd_par_24x24` with 100% bitwise hash equality across `T=1..8`).
- Upgraded `universal-contact-manifold3d-nim` to v1.1.0 and extracted/checked in `universal-static-bvh3d-nim` v1.0.0 and `universal-heightfield3d-nim` v1.0.0.

## Next Queue (Cycles 36–38 -> Build Slice 10)

1. **Extended Joint Suite & Articulated Multibody:** Prismatic (slider), fixed/weld, cone-twist/swing-twist ragdoll limits, breakable joints, or Featherstone reduced-coordinate articulated chains in `TGS_Soft`.
2. **Soft-Body vs Terrain (`StaticTriMesh` / `HeightField`) Coupling:** Colliding cloth and tetrahedral soft bodies against static triangle meshes and heightfields at zero steady-state allocations.
3. **`cloth_swept_ccd_par` Multi-Core Scaling Profile:** Diagnose and eliminate the flat `T=1..4` / `T=8` slowdown in `cloth_swept_ccd_par_24x24` while preserving 100% bitwise determinism and `0.00 allocs/step`.

## Done: Cycle 36 (Slot 0) — Extended Joint Suite in `TGS_Soft`

Answered in `037-extended-joint-suite-prismatic-weld-swing-twist-motors-breakable.md`:
- Weld = 3×3 point-to-point block + 3×3 angular block with **world-space** error `rotVec(c_B·conj(q0)·conj(c_A))`; cantilever sag mass-independent (1/10/100 kg): max anchor sep `2.0063e-3 m`, max angular error `3.4645e-3 rad` at 30 Hz; free welded pair `|ΔL|/|L0| = 3.46e-5` (f32) / `3.44e-5` (f64).
- Prismatic = 2×2 perpendicular block + angular lock + axial limits/motor/servo; velocity motor `1.500000 m/s`; servo reaches target with no overshoot; lateral-kick transient perp drift `0.116 m` (30 Hz) settling to `3.9e-3 m`; limit overshoot `1.87 cm` with rebound.
- Swing-twist limits need per-substep warm starting of limit impulses: `6 m/s` kick cone overshoot `106.96° → 12.72°`. Decomposition exact (≤ `3.4e-7` f32 / `5.6e-16` f64) but twist ill-conditioned near 180° swing (perturbation amplification `1.71 rad` at 0.01°).
- Breakable joints: static `|λ_last|/h = mg` exactly and substep-independent; impact spikes only visible in per-substep peak `|λ|/h` (`489.810 N` vs end-of-frame `9.810 N` for `Δv = -2 m/s`).
- Open for Slot 1/2: anchor-separation transient when limits engage (`0.105 m`), prismatic limit rebound, break threshold semantics (force vs impulse), 180° singularity policy, gravity-loaded twist excess with f32/f64 divergence.

## Done: Cycle 37 (Slot 1) — Coupled Schur-Complement Joints, Exact Analytical Swing-Twist Jacobians & Speculative Limits

Answered in `038-coupled-joints-exact-swing-twist-jacobians-and-speculative-limits.md`:
- Diagnosed `0.105 m` swing-twist anchor separation and `0.116 m` prismatic lateral drift as uncoupled effective-mass softening (`m r²/I = 38.5–151` drops effective `30 Hz` frequency to `2.4–4.8 Hz`). Exact Schur-complement coupling cuts Weld cantilever sag **7.27×** (`2.761e-4 m`, `0.000000 rad`), Prismatic lateral drift **33.8×** (`3.429e-3 m`, late `6.13e-20 m`), and Swing-Twist `6 m/s` kick anchor separation **19.0×** (`5.546e-3 m`, matching unlimited ball-socket `5.5455e-3 m`; `swExc = 0.74°`).
- Diagnosed `scGrav 80°×20°` `37°` twist excess, `+24.1 J` energy explosion, and `f32`/`f64` divergence: naive `rotate(cA·sw, x̂)` twist axis is off by **`25.54°`** at 50° swing and radial/chord ellipse axes violate `J ∥ ∇C`. Exact analytical Jacobians (FD-verified to `2.27e-10` / `7.37e-09`, zero Newton ellipse solver) give zero energy gain (`maxE = -0.004 J`), `sep = 0.7239 mm`, `swExc = 1.85°`, `twExc = 0.62°`, and 4-digit `f32`/`f64` identity.
- Box2D-v3-style speculative prismatic limits + `useBias = false` relaxation eliminate overshoot and rebound completely (`maxX = 0.500000 m`, `minAfterHit = 0.500000 m`, `finalVx = 0.000000`).
- Frame-averaged breakable force `|∑_s λ_s| / dt` captures both static load (`9.810 N`) and `Δv = -2 m/s` impact (`129.810 N`) identically across `substeps = 2, 4, 8`; `swW >= 0.05` singularity guard handles `170°×170°` cones cleanly.
## Done: Cycle 38 (Slot 2) — Build Slice 10 Pre-Flight Spec

Answered in `039-slice10-preflight.md`:
- Audited `src/nim_physics/dynamics/{joints,world}.nim` and `math/mat3.nim`, catching 7 live codebase traps: (1) immutable `warmStartOneJoint`/`warmStartJoints` preventing stale unilateral limit clearing, (2) 8 distinct substep loops in `world.nim` requiring breakable impulse accumulation, (3) `addJoint` `q0` auto-capture from live poses, (4) `mat3.inverse` `eps^2` silent-zero cutoff vs `joints.nim` `eps^3` guard (scale-invariant `invertSym3x3`/`invertSym2x2`), (5) waking sleeping bodies on motor/servo/limit/break mutators and break events, (6) `jkHinge` backwards compatibility, (7) zero-alloc `lastBrokenJoints` & automatic `collideConnected` re-enable on break.
- Froze flat `JointDef[T]`/`JointState[T]` layout, constructors, `PhysicsWorld` accessors/mutators, tightened `JX-1..JX-10` verification gates (`f32` & `f64`), and `universal-swing-twist3d-nim` Cartograph extraction spec.

### Plan: Cycle 39 (Slot 3 — Build Slice 10 Implementation)
- Create/validate/check in `universal-swing-twist3d-nim` via Cartograph and import from `cg/` in `joints.nim`.
- Implement `jkWeld`, `jkPrismatic`, `jkSwingTwist`, motors/servos, and breakable joints in `joints.nim` + `world.nim`, verify `JX-1..JX-10` and full `nimble test` across `f32`/`f64`/Debug/Release/ARC/ORC.

## Done: Cycle 39 (Slot 3) — Build Slice 10 (Extended Joint Suite)

Completed in `040-slice10-build-results.md`:
- Extracted, validated, and checked in `universal-swing-twist3d-nim` v1.0.0 and imported directly in `src/nim_physics/dynamics/joints.nim`.
- Implemented `jkWeld`, `jkPrismatic`, `jkSwingTwist`, `jmmVelocity`/`jmmServo` motors, and substep-invariant breakable joints across all 8 substep loops in `world.nim`, resolving all 7 pre-flight traps.
- Verified 221/221 tests across Debug, Release ARC, and Release ORC, `JX-1..JX-10` in `float32` & `float64`, bitwise `step == stepParallel(4)`, and `0.00 allocs/step`.

## Open: Cycle 40+ (Slice 11 Research Window)

1. **Compound Shapes & Multi-Shape Bodies** — `skCompound` (static/dynamic multi-convex assemblies with per-child local transforms, exact composite inertia via parallel-axis theorem, BVH/leaf narrowphase dispatch) vs **Reduced-Coordinate Articulations (Featherstone ABA)** for high-mass-ratio robotics & zero-stretch chains.
2. **Exact-Momentum Anisotropic Rigid-Body Rotation in `PhysicsWorld`** — investigate why `gmSplitting` diverged in `world.nim` `integrateBodyForces` (it discarded the updated `qt` and only kept `wt`!) and whether symplectic splitting can restore `< 1e-6` angular-momentum conservation for free anisotropic tumbling bodies.

## Done: Cycle 40 (Slot 0) — Compound Shapes, Composite Inertia & BVH Child Dispatch

Answered in `041-compound-shapes-composite-inertia-and-bvh-dispatch.md`:
- Prioritized **Compound Shapes (`ckCompound`)** for Build Slice 11 over Featherstone ABA (unlocks non-convex dynamic bodies engine-wide with zero `BodyState`/`TGS_Soft` overhead, and serves as prerequisite for articulated links).
- Audited `arena.nim` `computeBodyInvInertia`: caught unnormalized `skCapsule` inertia approximation (derived exact cylinder+hemisphere parallel-axis formula) and coarse `skConvexHull` cube fallback.
- Verified Steiner parallel-axis theorem + cyclic Jacobi 3×3 symmetric eigensolver in Nim 2.4.4 (`-d:release --mm:arc`): 10k-matrix stress `maxRecon = 6.248e-7` (f32) / `1.486e-15` (f64), `minDet = +1`, `229–322 ns/call`; 8-octant solid box invariance `4.664e-8` (f32) / `8.687e-17` (f64).
- Measured child-AABB dispatch crossover (`N = 2..128`, 100k queries): `N <= 4` linear scan (`≤ 7.0 ns`), `N > 4` flat BVH (`2.51×` at `N=8` to `7.42×` at `N=64`).
- Audited all 24 `universal-*-nim` Cartograph widgets: reuse `universal-contact-manifold3d-nim` (`clusterContactsByNormalInto`), `universal-aabb3d-nim`, `universal-quat3d-nim`; proposed new `universal-inertia3d-nim` / `universal-sym-eigen3x3-nim` extraction.

## Done: Cycle 41 (Slot 1) — Compound Narrowphase, Dual-BVH, Kallay Inertia & `gmSplitting` Diagnosis

Answered in `042-compound-narrowphase-dual-bvh-kallay-and-gmsplitting.md`:
- Verified 5 real `TGS_Soft` compound scenarios (`f32`/`f64`, `substeps=4`, `cg/universal_contact_manifold3d_nim`): 4-leg table (`96.1–99.6%` warm-start, `0.0000°` tilt), 8-leg table (`0.0000°–0.0006°` tilt), L-bracket floor+wall corner (`maxM=2`, `|v|=1.6e-11/2.3e-17`), 2-table dynamic stack, and table on `StaticTriMesh`. Confirmed `MaxPairManifolds = 4` is sufficient and caught the body-COM `localA`/`localB` recomputation trap.
- Benchmarked `Compound vs Compound` traversal (`4×4..64×64`): smaller-outer-loop + larger-inner-BVH beats dual-BVH by **`1.43×–2.72×`** across all sizes with exact pair-set identity.
- Eliminated Jacobi 16-sweep tail via Golub–Van Loan per-entry stopping (`maxSw = 5`, `0/10,000` hits at 16, `180.3 ns/call` `f32`); verified Kallay (2006) polyhedral inertia (`461.9 ns`, eliminating `100×` slender-hull overestimate); established $N \le 4$ child-AABB union broadphase rule (cutting `5.54×` cross bloat to `1.00×`).
- Diagnosed `world.nim` `gmSplitting` double bug (`wBody` passed instead of `lBody = iBody * wBody`); 3-line Fix A cuts 10s energy drift `5,560×` (`1.81e-1 → 3.25e-5`) and $|L|$ drift `20×` (`1.90e-1 → 9.65e-3`).

### Next: Cycle 42 (Slot 2 — Build Slice 11 Pre-Flight Spec)
1. Audit all `arena.nim`, `world.nim`, `queries.nim`, and `determinism.nim` touchpoints for `ckCompound` (body creation, broadphase AABB refresh, serial & parallel narrowphase, raycast/sweep/overlap `subShapeIdx`, `reserveScratch` 0.00 allocs/step, sleeping, `gmSplitting` Fix A).
2. Freeze exact `CompoundChild[T]`, `CompoundShape[T]`, `createCompoundBody`, and `universal-inertia3d-nim` Cartograph extraction APIs.
3. Finalize `CMP-1..CMP-9` numerical invariant gates for Cycle 43 (Build Slice 11).

## Done: Cycle 42 (Slot 2) — Build Slice 11 Pre-Flight Spec

Answered in `043-slice11-preflight.md`:
- Audited live `arena.nim`, `shapes.nim`, `world.nim`, and `tri_narrowphase.nim`, catching 8 concrete integration traps before coding (3 dynamic broadphase `computeAabb(sim.shape)` bypasses at `world.nim:663, 785, 1351`; CCD dummy-sphere sweep at `world.nim:761`; post-cluster parent-COM `localA`/`localB`; 7-branch `evalNarrowPairMulti` normal sign table; `skConvexHull` optional `hullTris` + tight-AABB fallback; `stepParallel` stack-only `gcsafe` scratch; `destroyBody` swap-remove `staticColliderIdx`; and `gmSplitting` 3-line Fix A at `world.nim:638`).
- Froze exact APIs for `math/inertia.nim`, `collision/compound.nim`, `collision/compound_narrowphase.nim`, `PhysicsWorld.createCompoundBody`, `WorldRayHit`/`WorldSweepHit` `subShapeIdx`, `CMP-1..CMP-10` invariant gates, and Cartograph plan (reuse `universal-contact-manifold3d-nim` v1.1.0; honestly skip `universal-static-bvh3d-nim` as triangle-mesh-specific; extract `universal-inertia3d-nim` v1.0.0).

### Next: Cycle 43 (Slot 3 — Build Slice 11)
1. Implement `math/inertia.nim` extensions, `collision/compound.nim`, `collision/compound_narrowphase.nim`, `arena.nim` & `world.nim` `ckCompound` integration + `gmSplitting` Fix A, `tests/test_compound_and_inertia.nim`, and `compound_tables_8` in `benchmarks/bench_suite.nim`.
2. Verify all `nimble test`, Release ARC/ORC, `CMP-1..CMP-10`, and `nimble bench_allocs` (`0.00 allocs/step`, `T=1..8` bitwise hashes).
3. Extract, validate, and check in `universal-inertia3d-nim` via Cartograph.

## Done: Cycle 43 (Slot 3) — Build Slice 11 (Compound Shapes, Composite Inertia & `gmSplitting` Fix A)

Answered in `044-slice11-build-results.md`:
- Implemented `math/inertia.nim` extensions (`symEigen3x3`, `capsuleInertia`, `polyhedralMassProperties`, `combineMassProperties`), `collision/shapes.nim` `hullTris` & `primitiveMassProperties`, `collision/compound.nim`, `collision/compound_narrowphase.nim`, `arena.nim` & `world.nim` `ckCompound` integration + `gmSplitting` Fix A, `tests/test_compound_and_inertia.nim`, and `compound_tables_8` in `benchmarks/bench_suite.nim`.
- Verified all 11 `nimble test` files and `CMP-1..CMP-10` across `float32`/`float64` in Debug ORC and Release ARC (`gmSplitting` `f64` `maxRelT=4.65e-05`, `maxRelL=4.78e-03`; 4-leg table `0.0000°` tilt, `100.0%` warm-start; `compound_tables_8` `0.00 allocs/step`, `0.0568 ms` f32 / `0.0563 ms` f64, 100% bitwise-exact `T=1..8` hashes).
- Reused `cg/universal_contact_manifold3d_nim` v1.1.0 and extracted/validated/checked in `universal-inertia3d-nim` v1.0.0 to Cartograph.

## Open: Cycle 44+ (Slice 12 Research Window)

1. **Reduced-Coordinate Articulations (Featherstone ABA)** — Articulated-Body Algorithm (ABA) / multi-body reduced-coordinate solver for high-mass-ratio robotic arms, ragdolls, and zero-stretch chains, coupled cleanly with `TGS_Soft` contact impulses and `ckCompound` link inertia.
2. **Conservative Advancement / Rotational Swept CCD for Compound & Convex Bodies** — Extending `finishStepPostSolve` beyond linear sphere-cast to handle fast-spinning slender bodies and compound assemblies without tunneling.
3. **Serialization / Snapshot & Determinism Replay** — Zero-loss binary/JSON world state snapshot & restore for deterministic replay, debugging, and scientific simulation checkpointing.

## Done: Cycle 44 (Slot 0) — Reduced-Coordinate Articulations: 6D Spatial Algebra & Featherstone ABA

Answered in `045-featherstone-aba-spatial-algebra-and-articulations.md`:
- Designed and prototyped generic `T: SomeFloat` 6D Plücker spatial algebra (symmetric 3×3 block inertia congruence) and unified fixed/floating-base $O(n)$ Featherstone ABA + RNEA (`vault/prototypes/aba_proto.nim`, `aba_rk4_bench.nim`).
- Verified exact ABA/RNEA inverse to `1.11e-15` (`f64`) / `4.77e-07` (`f32`), 10,000:1 mass-ratio chain (`0.00` stretch, `7.36e-11` energy drift in RK4), floating-base momentum conservation under internal torques (`P 1.08e-07`, `L 1.89e-07`), stiff implicit PD servos ($k_p=10^5, k_d=10^3$ @ 60 Hz), and `1.94–3.31 µs/ABA` throughput.
- Searched Cartograph: confirmed no existing Featherstone/ABA/spatial-algebra widget; planned reuse of `universal-inertia3d-nim`, `universal-quat3d-nim`, `universal-swing-twist3d-nim` and extraction of `universal-featherstone-aba-nim`.

### Next: Cycle 45 (Slot 1 — Articulation Impulse Coupling, Joint Limits & World Integration)
- Prototype $O(n)$ impulse-response / operational-space inverse inertia ($J M^{-1} J^T$ via Featherstone impulse propagation) to couple reduced-coordinate articulations with `TGS_Soft` contacts (static/trimesh/heightfield/compound/maximal rigid bodies).
- Design 1-DOF joint limits & 3-DOF spherical swing-twist cone limits (reusing `universal-swing-twist3d-nim`) inside the impulse loop.
- Benchmark coupled articulation–contact stacks/ragdolls and verify `0.00 allocs/step` scratch layout.

## Done: Cycle 45 (Slot 1) — Articulation Impulse Coupling, Joint Limits & `TGS_Soft` World Integration

Answered in `046-articulation-impulse-coupling-limits-and-world-integration.md`:
- Implemented and verified $O(d)/O(n)$ Featherstone impulse propagation (`querySpatialImpulseResponse`, `queryJointInvMass1/3`, `applyImpulseFullTree`, `queryPairSpatialInvMass`) reusing Pass 2's cached `U1/D1/U3/D3inv/cholBase` factors at `0 B` heap delta over 1,000 steps; exact to `1.78e-15`–`3.55e-15` (`f64`) / `1.43e-6`–`3.82e-6` (`f32`) against dense RNEA $M^{-1}$ across fixed & floating bases and cross-branch self-collision.
- Verified 3-DOF spherical swing-twist limit Jacobians reusing Cartograph `universal-swing-twist3d-nim` (`jBody = rotate(conj(qi), axisLocal * scale)`) against central finite differences (`2.60e-9` swing, `1.44e-10` twist in `f64`).
- Verified elastic floating-base articulation ↔ free maximal rigid body collision (`vnErr 5.21e-16`, `dP 5.78e-16`, `dL 3.10e-16`, `dKE 6.75e-16`), 7-link floating ragdoll drop with 1-DOF + 3-DOF limits & 2×2 Coulomb friction (`2.60 mm` max pen, `0.064 ms/frame` `f32`), and proved keeping implicit $\tilde{M}^{-1}$ in the impulse pass cuts stiff-PD contact sag **6.4×** (`63.8 mm` vs `407.8 mm`, or `0.00 mm` with hard Baumgarte) at zero extra factorizations.

## Done: Cycle 46 (Slot 2) — Build Slice 12 Pre-Flight Spec

Answered in `047-slice12-preflight.md`:
- Audited live `mat3.nim`, `quat.nim`, `broadphase.nim`, `arena.nim`, `joints.nim`, `world.nim`, and `bench_suite.nim`; caught and resolved 9 integration traps before coding.
- Frozen exact public APIs for `mat3.nim` additions, `spatial.nim`, `articulation.nim`, and `PhysicsWorld` articulation hooks, plus `ART-1..ART-10` numerical invariant gates and `universal-featherstone-aba-nim` Cartograph extraction plan.

### Next: Cycle 47 (Slot 3 — Build Slice 12)
- Implement `mat3.nim` ops, `spatial.nim`, `articulation.nim`, and `world.nim` articulation integration.
- Implement `tests/test_slice12_articulations.nim` (`ART-1..ART-10` across `f32`/`f64`) and `articulation_ragdolls_8` benchmark (`0.00 allocs/step`, exact `T=1..8` hashes).
- Verify full `nimble test`, extract & validate `universal-featherstone-aba-nim` v1.0.0 in Cartograph.

## Done: Cycle 47 (Slot 3) — Build Slice 12 (Reduced-Coordinate Articulations)

Implemented `spatial.nim`, `articulation.nim`, `mat3.nim` additions, `PhysicsWorld` articulation integration, `ART-1..ART-10` (`tests/test_slice12_articulations.nim`), `articulation_ragdolls_8` benchmark (`0.00 allocs/step`, exact `T=1..8` hashes), reused `universal-swing-twist3d-nim`, and extracted `universal-featherstone-aba-nim` v1.0.0. Recorded in `048-slice12-build-results.md`.

## Discovered in Cycle 47 (Build Slice 12) — Next Research Queue

1. **Global `collideWithSpeculative` exact-grazing dead zone:** `collideShapes` (strict penetration) and `gjkClosestShapes` (`distance > 0`) leave a zero-measure dead zone at `dist == 0` (up to `~1e-3` in `f32` on large boxes). Guarded for articulations via `collideArtConvex`; evaluate a clean narrowphase fix for maximal bodies as well.
2. **Parallel per-articulation dispatch & articulation spatial queries:** Dispatch independent articulations across `ForkJoinPool` threads when not sharing dynamic maximal-body islands, and add `world.raycast` / `world.sweepShape` support for articulated link colliders.
3. **Articulation contact warm-starting & loop-closure constraints:** Add persistent contact impulse warm-starting for articulated links and bilateral loop-closure constraints (e.g., four-bar linkages, closed robotic mechanisms) coupled via `queryPairSpatialInvMass`.

## Done: Cycle 48 (Slot 0) — Rotational Swept CCD & Quadratic Axial-Projection Conservative Advancement (Q-APCA)

Answered in `049-rotational-swept-ccd-and-conservative-advancement.md`:
- Derived and proved unconditionally conservative **Axial-Projection CA (APCA)** and **Quadratic Taylor APCA (Q-APCA)** using exact time-invariant body-local axial radius $r_{\text{axis}}$ and 2-support-call instantaneous approach rate $V_0$ + centripetal acceleration bound $A_{\max}$, plus **Exact Cylinder + Sagitta Rotational Swept AABBs** (`sweptRotationalAabb`).
- Empirically verified in Nim 2.4.4 (`vault/prototypes/rot_ccd_proto.nim`, `rot_ccd_qapca.nim`): 0/2,000 swept-AABB violations (`f32`/`f64`, 35% tighter volume vs bounding sphere); Q-APCA cuts iterations **10.9×** on long-axis spin, **54.5×** on in-plane spin, eliminates grazing Zeno stalls (**128 timeout → 28 iters `tsSeparated`**), and runs at **14.46 µs (`f32`) / 15.96 µs (`f64`)** per bilateral tumbling query.
- Uncovered a latent coplanar-tetrahedron degeneracy bug in `src/nim_physics/collision/gjk_epa.nim` (`pointOutsidePlane` comparing volume to `eps^2`), causing 3/20,200 false-positive GJK intersections in `f32` (and 4/250,000 in `f64` at 12.86 cm separation); scheduled scale-aware fix for Build Slice 13.
- Audited Cartograph: confirmed no rigid rotational CA/TOI widget exists; planned reuse of `universal-quat3d-nim`/`universal-aabb3d-nim`/`universal-gjk-epa3d-nim` and extraction of `universal-rotational-ccd3d-nim` v1.0.0.

## Done: Cycle 49 (Slot 1) — World-Level Rotational CCD Pipeline, Compound/TriMesh/HeightField Sweeps & Post-TOI Response

Answered in `050-world-rotational-ccd-pipeline-and-post-toi-response.md`:
- Audited `world.nim` `finishStepPostSolve` & `sweepShape` (7 flaws caught, including heap `{.closure.}` allocations in `gjkClosestShapes` and `seq` allocations in triangle sweeps).
- Built zero-allocation generic `gjkClosestDirect[T, SA, SB]` (with scale-aware `pointOutsidePlane` fix) + stack-only `TriShape[T]` in `vault/prototypes/rot_ccd_world_proto.nim`: **6.62 µs (`f32`) / 6.79 µs (`f64`)** per bilateral tumbling query (**2.18×–2.35× faster** than Cycle 48), **`0 B` heap allocs** across 500 queries.
- Designed & verified: $0.5 r_{\text{inner}}$ trigger threshold, two-tier swept broadphase (persistent BVH + `ccdFastDyn`), deterministic `(toi, bodyA, bodyB)` bilateral clamping of BOTH `deltaPos` & `deltaRotVec` (zero post-clamp penetration without arbitrary `-1e-3` backoff), piecewise 2-pass stale-partner re-sweep, and exact bilateral TOI impact impulses (`|dP|=7.11e-15`, `|dL|=2.40e-15`, `dKE=-9.09e-13` for $e=1$ in `f64`; strictly dissipative for $e<1$).
- Caught & solved the **resting-contact internal-edge seam ghost-hit trap** on flat tessellated `ckTriMesh`/`ckHeightField` via `classifyTriRegion` + `fixupInternalEdgeNormal` + approach-velocity filter (`validHits=0, ghostRejected=1` while genuine impacts still catch cleanly).

### Next: Cycle 50 (Slot 2 — Build Slice 13 Pre-Flight Spec, `gjk_epa.nim` Fix Audit & `CCD-1..CCD-10` Invariant Plan)
- Audit live `gjk_epa.nim`, `queries.nim`, `world.nim`, `arena.nim`, and `cg/universal_gjk_epa3d_nim` for integration traps.
- Freeze exact module APIs (`collision/rotational_ccd.nim`, `PhysicsWorld` `finishStepPostSolve` CCD pass, `WorldScratch` fields, `SolverConfig` CCD knobs), `CCD-1..CCD-10` numerical invariant gates, and `universal-rotational-ccd3d-nim` Cartograph extraction spec.

## Done: Cycle 50 (Slot 2) — Build Slice 13 Pre-Flight Spec

Answered in `051-slice13-preflight.md`:
- Audited live `gjk_epa.nim`, `cg/universal_gjk_epa3d_nim`, `shapes.nim`, `broadphase.nim`, `static_bvh.nim`, `heightfield.nim`, `compound.nim`, `tri_narrowphase.nim`, `queries.nim`, `arena.nim`, `solver.nim`, `world.nim`, `tests/test_dynamics.nim`, and `benchmarks/bench_suite.nim`; caught and resolved 10 concrete integration traps before coding.
- Frozen exact public APIs for `src/nim_physics/collision/rotational_ccd.nim`, `WorldScratch` CCD buffers, `world.sweepShapeRotational`, and `finishStepPostSolve` bilateral rotational TOI pipeline, plus `RCCD-1..RCCD-10` numerical invariant gates and Cartograph extraction/update plan (`universal-rotational-ccd3d-nim` v1.0.0 & `universal-gjk-epa3d-nim` v1.1.1).

### Next: Cycle 51 (Slot 3 — Build Slice 13)
- Sync scale-aware `pointOutsidePlane` coplanar-tetrahedron fix in `gjk_epa.nim` & `cg/universal_gjk_epa3d_nim` (validate & check in v1.1.1).
- Export `classifyPointOnTriangle*` in `tri_narrowphase.nim`, implement `src/nim_physics/collision/rotational_ccd.nim`, and integrate the zero-alloc bilateral rotational CCD pipeline + `sweepShapeRotational` in `world.nim` (and export in `nim_physics.nim`).
- Implement `tests/test_slice13_rotational_ccd.nim` (`RCCD-1..RCCD-10` across `f32`/`f64`) and `rotational_ccd_blades` benchmark (`0.00 allocs/step`, exact `T=1..8` hashes).
- Verify full `nimble test` (Debug, Release ARC, Release ORC) and extract, validate, and check in `universal-rotational-ccd3d-nim` v1.0.0 in Cartograph.

## Done: Cycle 51 (Slot 3) — Build Slice 13 (Rotational Swept CCD & Bilateral World TOI)

Implemented `src/nim_physics/collision/rotational_ccd.nim`, dual `src/`/`cg/` scale-aware GJK coplanar-tetrahedron fix (`universal-gjk-epa3d-nim` v1.1.1), exported `classifyPointOnTriangle*`, bilateral rotational TOI pipeline + `sweepShapeRotational` in `world.nim`, `RCCD-1..RCCD-10` (`tests/test_slice13_rotational_ccd.nim`), `rotational_ccd_blades` benchmark (`0.00 allocs/step`, exact `T=1..8` hashes), and extracted `universal-rotational-ccd3d-nim` v1.0.0. Recorded in `052-slice13-build-results.md`.

## Discovered in Cycle 51 (Build Slice 13) — Next Research Queue

1. **Speculative-contact vs TOI-pose interaction for high-speed `ccdEnabled` bodies:** Cap `pairSpec` to `cfg.speculativeMargin` for `ccdEnabled` pairs so `TGS_Soft` does not pre-solve high-speed rotational impacts at start-of-step `t = 0` poses before Q-APCA reaches the true TOI pose.
2. **Parallel Pass-1 Q-APCA dispatch for large CCD scenes:** Parallelize Pass-1 `evalCcdPair` across `ForkJoinPool` threads with deterministic slot compaction before chronological sorting.

## Done: Cycle 52 (Slot 0) — 3D PBF / XPBD-PBF Kernels, Akinci Boundary Particles & CSR Neighbor Search

Answered in `053-pbf-xpbd-kernels-boundaries-and-neighbor-search.md`:
- Verified 3D Poly6/Spiky, Cubic Spline, and Wendland C2 kernels analytically and numerically (`4.44e-16` f64 integral error, `1.77e-10` rel FD gradient error).
- Caught & solved 24–34% wall-clamp volume collapse via Akinci (2012) 2-layer static boundary particles (`H = 0.411 m` vs `0.400 m`, `0.13%` interior density error at 4 substeps).
- Empirically proved **Wendland C2** eliminates SPH pairing instability (`dMin/dx = 0.62–0.73` vs `0.096` Cubic Spline / `0.310` Poly6+Spiky), cuts equilibrium KE **29.7×** vs Poly6+Spiky, and runs **29% faster** than Cubic Spline without needing $s_{\text{corr}}$.
- Validated 3D dam-break surge front against Martin & Moyce (1952) (`Z98/a = 1.354, 1.958, 2.573, 3.190, 3.807` at `t*sqrt(g/a) = 1.03..3.01`) and benchmarked Morton Z-order CSR (`1.06×` speedup on scrambled 4096 particles).
- Audited Cartograph: no fluid/PBF/SPH widget exists; planned reuse of `universal-radix-sort64-nim` / `universal-fork-join-pool-nim` / `universal-fp-state-hash-nim` and extraction of `universal-pbf-fluid3d-nim` v1.0.0.

### Next: Cycle 53 (Slot 1 — Two-Way Akinci Fluid–Rigid Coupling, Archimedes Buoyancy & Hydrostatic Pressure Convergence)
- Diagnose `30.5%` hydrostatic $P(y)$ error (Neumann boundary pressure mirroring $\lambda_b = \lambda_i$ vs $\lambda_b = 0$, Jacobi vs Gauss-Seidel/SOR).
- Prototype exact momentum/angular-momentum-conserving two-way Akinci (2012) fluid–rigid coupling + boundary-particle surface samplers (`skSphere`, `skBox`, `skCapsule`) + Archimedes buoyancy verification.
- Prototype Macklin & Müller (2013) vorticity confinement & bitwise-exact `T = 1..8` parallel PBF dispatch.

## Done: Cycle 53 (Slot 1) — XPBD-PBF Hydrostatic Accuracy, Two-Way Fluid–Rigid Coupling, Vorticity & Parallel Determinism

Answered in `054-pbf-hydrostatic-two-way-coupling-and-parallelism.md`:
- **Stevin's Law resolved:** Identified 77% side-wall $\lambda_b=0$ proximity as the cause of Cycle 52's `30.5%` $8\times 8\times 8$ error; verified Wendland C2 lattice gradient completeness (`0.998313`) and $10\times 8\times 10$ center-column $dP/dy$ slope accuracy (`0.6–3.5%`, mean rel error `8.58%`). Proved Neumann mirroring ($\lambda_b=\lambda_i$) breaks $\mathbf{J}\mathbf{M}^{-1}\mathbf{J}^T$ symmetry (`KE` 135× noisier, `+12–14%` surface swell) and unilateral $\lambda$ warm-starting explodes (`H=42–132 m`). Selected variational XPBD ($\lambda_b=0$) Jacobi ($\omega=0.50$) default + opt-in serial GS ($\omega=1.0$).
- **Two-Way Akinci + XPBD Fluid–Rigid Coupling:** Derived exact variational generalized inverse mass $S_i$ for dynamic rigid bodies (`|sumP|=0`, `|sumL|=9.76e-19` per constraint; 80-step zero-G slug impact `max|dP|=7.11e-15` f64 / `3.82e-06` f32). Verified inset-$0.5\Delta x$ Fibonacci-sphere Archimedes buoyancy: `45.2%` / `72.7%` / `100.0%` vs analytical `50%` / `75%` / `100%`.
- **Vorticity & Parallel Determinism:** Verified volume-scaled Macklin & Müller (2013) vorticity confinement ($\varepsilon_{\text{vort}} \in [0.005, 0.05]$) and **100% bitwise-identical `T=1..8` hashes (`0x6b2dc7941261d7dc`)** reusing Cartograph `cg/universal_fork_join_pool_nim` and `cg/universal_fp_state_hash_nim`.

### Next: Cycle 54 (Slot 2 — Build Slice 14 Pre-Flight Spec)
- Audit live `world.nim`, `arena.nim`, `shapes.nim`, `pool.nim`, `radix_sort.nim`, `determinism.nim`, and `benchmarks/bench_suite.nim` for integration traps (especially deterministic parallel two-way fluid–rigid impulse reduction across `T=1..8` and 2-pass parallel CSR neighbor search).
- Freeze exact public APIs for `src/nim_physics/fluid/{kernels,boundary,pbf_solver,coupling}.nim`, `FLD-1..FLD-10` numerical invariant gates, `pbf_dam_break_1728` benchmark, and `universal-pbf-fluid3d-nim` v1.0.0 Cartograph extraction spec.

## Done: Cycle 54 (Slot 2) — Build Slice 14 Pre-Flight Spec (Layer 6: 3D XPBD-PBF Fluids & Two-Way Rigid Coupling)

Answered in `055-slice14-preflight.md`:
- Audited live `world.nim`, `arena.nim`, `shapes.nim`, `soft/coupling.nim`, `pool.nim`, `radix_sort.nim`, `determinism.nim`, `nim_physics.nim`, `benchmarks/bench_suite.nim`, and `cg/universal_spatial_hash3d_nim` — caught and resolved **10 integration traps** before coding.
- Empirically verified thread-safe **2-pass parallel CSR neighbor search** (stack-27 bucket dedup + power-of-two bitmask, zero `seenStamp`) in `vault/prototypes/pbf_parallel_csr_and_coupling_preflight.nim`: **1.880 ms (`T=1`) -> 0.562 ms (`T=4`, `3.34×`) -> 0.312 ms (`T=8`, `6.02×`)** on 1,728 particles (`46,216` CSR edges) with 100% bitwise-identical hash `0x4C112E3E0F3D453F`.
- Froze exact public APIs for `src/nim_physics/fluid/{kernels,boundary,pbf_solver,fluid_coupling}.nim`, `FLD-1..FLD-10` numerical invariant gates, `pbf_dam_break_1728` benchmark (`0.00 allocs/step`), and `universal-pbf-fluid3d-nim` v1.0.0 Cartograph extraction spec.

### Next: Cycle 55 (Slot 3 — Build Slice 14)
- Implement `src/nim_physics/fluid/{kernels,boundary,pbf_solver,fluid_coupling}.nim` and export in `src/nim_physics.nim`.
- Implement `tests/test_slice14_pbf_fluid.nim` (`FLD-1..FLD-10` across `f32`/`f64`) and add `pbf_dam_break_1728` to `benchmarks/bench_suite.nim` (`0.00 allocs/step`, exact `T=1..8` hashes).
- Verify full `nimble test` (Debug, Release ARC, Release ORC) + `nimble bench_allocs`.
- Extract, validate (`cartograph validate`), and check in (`cartograph checkin`) `universal-pbf-fluid3d-nim` v1.0.0 in Cartograph.

## Done: Cycle 55 (Slot 3) — Build Slice 14 (Layer 6: 3D XPBD-PBF Fluids & Two-Way Rigid Coupling)

Implemented `src/nim_physics/fluid/{kernels,boundary,pbf_solver,fluid_coupling}.nim` + umbrella exports in `src/nim_physics.nim`, verified `FLD-1..FLD-10` (`tests/test_slice14_pbf_fluid.nim`) and full 15/15 `nimble test` suite across `f32`/`f64`/Debug/ARC/ORC, added `pbf_dam_break_1728` benchmark (`3.53 ms` f32 `6.27×` / `3.74 ms` f64 `5.90×` at `T=8`, `0.00 allocs/step`, bitwise-exact `T=1..8` hashes), and extracted/validated/checked in Cartograph `universal-pbf-fluid3d-nim` v1.0.0. Recorded in `056-slice14-build-results.md`.

## Discovered in Cycle 55 (Build Slice 14) — Next Research Queue

1. **Morton Z-order Fluid Particle Re-Sorting (`universal-radix-sort64-nim`):** Periodic Z-order re-sorting for turbulent `N >= 8,192` particle fluid scenes to maintain L1/L2 cache locality in CSR neighbor search and Jacobi passes with `0.00 allocs/step`.
2. **Multi-Physics Fluid–Soft & Fluid–Articulation Coupling:** Coupling Layer 6 Akinci boundary particles with Layer 5 deformable meshes (`SoftBody[T]`) and Layer 3 Featherstone articulated trees (`Articulation[T]`).

## Done: Cycle 56 (Slot 0) — 3D Morton Z-Order Spatial Re-Sorting & Cache-Locality Scaling for XPBD-PBF Fluids

Answered in `057-morton-z-order-fluid-locality-and-scaling.md`:
- Verified 21-bit unsigned and signed-biased `[-1048576, 1048575]` 3D Morton round-trip exactness; 1 KB `Lut8` tiered encoder reaches `0.94 ns/op` (**4.85×** faster than magic-bit `4.56 ns/op`).
- Empirically confirmed $O(1)$ `FluidHashGrid[T]` + periodic Z-sort beats hash-free Morton binary-search CSR by **1.33×–1.42×** across `N = 1,728..16,896`.
- Measured full turbulent dam-break speedups on live `PbfFluidSystem[T]`: **1.12×–1.20×** at `N = 8,000..16,896` and **1.19×–1.26×** (`T = 1`) / **1.24×** (`T = 8`, `-12.71 ms/step` f32, `-13.08 ms/step` f64) at `N = 32,768` (`1,032,562` CSR edges), with optimal cadence `K = 8` (**40–70× ROI**).
- Verified **100% bitwise-exact** `T = 1, 2, 4, 8` hashes (`f32` & `f64`) and **`0.00 allocs/step`** under `-d:nimAllocStats`. Planned Cartograph extraction: `universal-morton3d-nim` v1.0.0 + `universal-pbf-fluid3d-nim` v1.1.0.

### Next: Cycle 57 (Slot 1 — Multi-Physics Two-Way Fluid–Soft Body & Fluid–Articulation Coupling)
- Research and prototype variational two-way coupling between Layer 6 `PbfFluidSystem[T]` and Layer 5 `SoftBody[T]` (cloth/tet-mesh Akinci surface particles & vertex impulses) and Layer 3 `Articulation[T]` (Featherstone $O(d)/O(n)$ impulse propagation on submerged/swimming articulated links).
- Verify linear/angular momentum conservation (`|dP|`, `|dL|`), Archimedes buoyancy on soft/articulated bodies, bitwise `T = 1..8` determinism, and `0.00 allocs/step`.

## Done: Cycle 57 (Slot 1) — Multi-Physics Two-Way Fluid–Soft Body & Fluid–Articulation Coupling

Answered in `058-fluid-soft-and-articulation-coupling.md` (prototype-level, scratch only):
- Soft coupling conserves linear momentum to roundoff in f64 (|dP| ~1e-12); angular drift ~1e-2 at E=1e4, dominated by the SNH solve at E>=1e5.
- Soft buoyancy: triangle-centroid samples with inset 0.65 dx give 49.5% vs 50% (f64, rho 0.5); rho 0.8 prefers inset 0.5 dx (78.9%).
- Articulation coupling floats with inset 0.5 dx, errors mostly within ~10 pp; positional impulses need the 1/dt_sub factor.
- Soft coupling is bitwise-exact across T=1..8. Articulation parallel pass A is not (shared scratch in `querySpatialImpulseResponse`); serial pass A is exact.
- Allocations: soft serial 0.00/step; articulation 4.00/step. Cloth patch did not wet.

### Next: Cycle 58 (Slot 2 — Build Slice 15 Pre-Flight: Morton Z-order fluid locality + Fluid–Soft Body & Fluid–Articulation two-way coupling)
- Freeze Slice 15 APIs and gates (FSC/FAC drafts in note 058), resolving: thread-safe articulation impulse-response scratch, zero-alloc articulation coupler scratch, density-dependent hydrodynamic inset policy, cross-link terms in articulation S, cloth–fluid validation, and soft-body angular drift at high stiffness.

## Done: Cycle 58 (Slot 2) — Build Slice 15 Pre-Flight Spec

Frozen in `059-slice15-preflight.md` and empirically verified on Nim 2.4.4 (Release ARC & ORC, `-ffp-contract=off`) via `vault/prototypes/slice15_preflight_verify.nim`:
- Resolved all 7 Cycle 57 open issues: exact precomputed $L\times L$ cross-link $K_{b,a}$ (`maxCrossErr=3.841e-14` f64) gives **100% bitwise-exact `serial, T=1, 2, 4, 8`** articulation parallel Pass A and **`0.00 allocs/step`** (serial, T=4, T=8, ARC & ORC).
- Caught critical live codebase traps: `initPbfFluid` ghost-particle `scratch.pred.len != n` asymmetry trap, Nim ARC `let s = fieldSeq` 12-alloc/step copy trap, unilateral $\lambda_i \le 0$ sign trap, and `ArtLinkDef.shape` auto-sampling.
- Validated cloth–fluid coupling (`FSC-4`): free vertical cloth curtain struck by 3 m/s fluid jet deflects `1.2993 m` with `|dP| = 5.380e-14` (f64) / `1.790e-05` (f32).

### Next: Cycle 59 (Slot 3 — Build Slice 15)
- Implement `universal-morton3d-nim` v1.0.0 + `src/nim_physics/math/morton3d.nim`, periodic Morton Z-sort in `pbf_solver.nim`, `precomputeSpatialInvInertia` in `articulation.nim`, and `FluidSoftCoupler[T]` / `FluidArticulationCoupler[T]` in `src/nim_physics/fluid/fluid_multiphysics.nim` (+ umbrella exports).
- Verify `MRT-1..3`, `FSC-1..5`, `FAC-1..4` and all existing `nimble test` suites across `f32`/`f64`/ARC/ORC.
- Validate & check in Cartograph widgets (`universal-morton3d-nim` v1.0.0; evaluate `universal-fluid-coupling3d-nim` v1.0.0 after gates pass).

## Done: Cycle 59 (Slot 3) — Build Slice 15 (Morton Z-Order Fluid Locality & Two-Way Fluid–Soft / Fluid–Articulation Coupling)

Verified in `060-slice15-build-results.md`:
- Implemented `universal-morton3d-nim` v1.0.0 + `src/nim_physics/math/morton3d.nim`, periodic Morton Z-sort + `particleIds` in `pbf_solver.nim`, `Mat6[T]` + `precomputeSpatialInvInertia` in `articulation.nim`, and `FluidSoftCoupler[T]` / `FluidArticulationCoupler[T]` in `src/nim_physics/fluid/fluid_multiphysics.nim`.
- Passed **16/16 `nimble test` suites** (preserving all Slice 14 golden hashes) and all 12 Slice 15 gates (`MRT-1..3`, `FSC-1..5`, `FAC-1..4`) across `float32`/`float64`, Debug, Release ARC, and Release ORC with `0.00 allocs/step` and 100% bitwise-exact `serial = T1 = T2 = T4 = T8` hashes.
- Upgraded `universal-pbf-fluid3d-nim` to v1.1.0 and extracted `universal-fluid-coupling3d-nim` v1.0.0 (all 3 widgets validated with 0 warnings and checked in).

## Done: Cycle 75 (Slot 3) — Build Slice 19 (`076-slice19-build-results.md`)

Implemented all three Build Slice 19 pillars (`rheology.nim`, Weiler 2018 Block-Jacobi PCG + Macklin 2014 granular friction in `pbf_solver.nim`, `SaWarmCache[T]` + `applyUnifiedFluidXsphCohesion` in `multiphysics_world.nim`), verified all 13 invariant gates in `float64` & `float32` (`tests/test_slice19_rheology_sawarm_mpxsph.nim`, 26/26 passed, `(0,0)` steady-state allocs in ARC & ORC, bitwise-exact `S==T1==T4==T8` & `SSE2==AVX2==ORC`), verified **20/20 `nimble test` files (376/376 tests, 0 failures)**, and validated/checked in Cartograph widgets `universal-rheology3d-nim` v1.0.0, `universal-pbf-fluid3d-nim` v1.4.0, and `universal-fluid-coupling3d-nim` v1.2.0.

### Next Queue (Cycle 76+ -> Build Slice 20 Candidates)
1. **Implicit Fluid–Dynamic-Solid Viscous Coupling:** Couple `dbSlab` dynamic rigid/soft/articulation boundary velocities into Weiler (2018) PCG for stiff viscoplastic mud/magma interacting with lightweight dynamic solids.
2. **Dynamic-Boundary Granular Friction:** Extend Macklin (2014) granular friction to `dbSlab` with equal-and-opposite reaction impulses for sand on moving articulated shovels / rigid scoops.
3. **Thermal / Phase-Change SPH Rheology:** Add per-particle temperature diffusion + Arrhenius viscosity $mu(T)$ for melting/freezing solids on top of `FluidRheologyDef[T]`.

## Done: Cycle 76 (Slot 0) — Monolithic Implicit Fluid–Dynamic-Solid Viscous Coupling & Dynamic-Boundary Granular Friction

Answered in `077-implicit-fluid-solid-viscosity-and-granular-dynamic-boundaries.md`:
- Proved frozen-$v_b$ semi-implicit viscous coupling explodes on lightweight dynamic solids (`1.07×` KE at $\mu=10$ up to `38,180×` at $\mu=10^4, m_R=0.005$); formulated and verified monolithic SPD coupled PCG across fluid + rigid ($6\times 6$ Cholesky) + soft ($3\times 3$) + Featherstone articulation ($O(L)$ symmetric $\mathbf{M}\mathbf{u}$, `|symErr|=1.11e-16`) with unconditional stability, exact rigid-rotation nullspace (`1.60e-16`), and `|dP|<=7.49e-9, |dL|<=4.54e-10`.
- Verified impulse-space dynamic-boundary Macklin (2014) granular friction with `1/nContacts` Jacobi averaging (`|dP|=8.44e-17`, `dKE<0`, `0.0000 m/s` stick for $a<\mu_s g$, `0.009%` kinetic slide error at $a>\mu_s g$).
- Audited Cartograph: planned Slice 20 upgrades to `universal-fluid-coupling3d-nim` (`v1.2.0 -> v1.3.0`) and `universal-pbf-fluid3d-nim` (`v1.4.0 -> v1.5.0`).

## Done: Cycle 77 (Slot 1) — Thermal / Phase-Change SPH Rheology & Dense Cholesky Articulation Preconditioning

Answered in `078-thermal-phase-change-sph-and-articulation-precond.md`:
- Verified Cleary & Monaghan (1999) harmonic-mean SPH thermal conduction in increment form ($\Delta T$-PCG, fixing `float32` Kelvin-offset stalling): unconditionally stable up to $\text{Fo}=11.6$ (where explicit blows up), exact DMP (`0.0` violation), and exact thermal energy conservation (`5.62e-16` f64 / `2.38e-9` f32).
- Verified Voller & Prakash (1987) conservative Newton–Picard latent-heat enthalpy PCG against 1D analytical Stefan solidification ($s(t)=2\lambda\sqrt{\alpha t}$): $O(\Delta x)$ front convergence (`4.99% -> 2.40%` at $N=80\to 160$) and exact energy balance (`1.92e-12` f64 / `1.35e-7` f32 vs `34.9%` error for 1-pass apparent-$c_p$), proving that omitting explicit flux post-updates prevents high-$\text{Fo}$ `float32` blowup.
- Verified Arrhenius, VFT, and mushy-zone $\mu(T, f_l) + \tau_y(f_l)$ coupled into Note 077 monolithic fluid–rigid viscous PCG across `1.0e+05×` viscosity contrast (`max |dE_th|/E = 1.50e-13`, `max |dP| = 1.40e-13` f64).
- Derived and verified exact $O(N_{\text{pairs}} + L\,n_{\text{dof}})$ assembly of $\mathbf{M}_{\text{art}} + \mathbf{D}_{\text{art}}$ via effective link spatial inertia $\mathbf{I}_l^{\text{eff}} = \mathbf{I}_l^{\text{sp}} + \mathbf{D}_l^{\text{sp}}$ (`asmErr <= 1.14e-13`, `asm+chol < 50 us`) + dense $n_{\text{dof}}\times n_{\text{dof}}$ Cholesky preconditioning: cuts 16-link PCG iterations by **`2.95×–7.44×`** (and wall-clock time by `2.82×–6.75×`) over Diagonal and Mass-Only while conserving $|\Delta P|, |\Delta L| \le 1.05\times 10^{-10}$ (f64).
- Audited Cartograph: planned Slice 20 upgrades to `universal-rheology3d-nim` (`v1.0.0 -> v1.1.0`), `universal-pbf-fluid3d-nim` (`v1.4.0 -> v1.5.0`), and `universal-fluid-coupling3d-nim` (`v1.2.0 -> v1.3.0`).

### Next: Cycle 78 (Slot 2 — Build Slice 20 Pre-Flight)
- Freeze exact Slice 20 APIs, SoA scratch memory layouts, and combined invariant test gates (`MV-1..MV-N`, `DG-1..DG-N`, `TH-1..TH-6`, `ART-PRE-1..ART-PRE-4`) covering:
  1. Monolithic SPD fluid–dynamic-solid implicit viscosity PCG with dense $n_{\text{dof}}\times n_{\text{dof}}$ Cholesky articulation block preconditioning,
  2. Dynamic-boundary Macklin (2014) granular Coulomb friction with `1/nContacts` Jacobi averaging,
  3. Thermal / phase-change SPH rheology (Cleary–Monaghan $\Delta T$-PCG, conservative Newton–Picard latent-heat enthalpy PCG, two-way fluid–solid heat transfer, and Arrhenius/VFT/mushy-zone $\mu(T, f_l)$).
- Run a combined end-to-end Nim prototype (`f32` & `f64`, `--mm:arc`, `-ffp-contract=off`) verifying all Slice 20 subsystems together before Cycle 79 implementation.

## Done: Cycle 78 (Slot 2) — Build Slice 20 Pre-Flight Spec Freeze

Frozen in `079-slice20-preflight.md` and empirically verified on Nim 2.4.4 (`-d:release --mm:arc` & `--mm:orc`, `-ffp-contract=off`, `float32` & `float64`) via `vault/prototypes/slice20_preflight_verify.nim`:
- Audited live `rheology.nim`, `pbf_solver.nim`, `multiphysics_world.nim`, `arena.nim`, `spatial.nim`, and `articulation.nim`, catching 7 integration traps (reconstructing rigid $\mathbf{I}_{w,r}$ from `sim.rot` + `invInertiaBody`, skipping standalone rheology & Step 8 `doVisc` when monolithic viscosity is active, thermal Morton-sort permutation & conditional golden-hash preservation, live `transformInertiaToParent`/`Mat3.cols` APIs, `ajFixed`+`armature`+`floatingBase` CRBA assembly without ARC closure captures, pinned soft-vertex exclusion, and 64-element chunk dot reductions).
- Verified CRBA assembly (`asmErr <= 3.553e-14` f64 / `1.144e-5` f32), thermal $\Delta T$-PCG + coupled solid (`|dE|/E = 0.000e+00`, `dmpViol = 0.000e+00`, bitwise-exact `ser==par`), and enthalpy/mushy-zone `>1.8e5×` viscosity contrast.
- Froze Slice 20 public APIs, zero-alloc SoA scratch layouts, `MV-1..4`, `DG-1..2`, `TH-1..3` gates, and Cartograph upgrade plan.

## Done: Cycle 79 (Slot 3) — Build Slice 20 (`080-slice20-build-results.md`)

- Implemented and verified all Slice 20 subsystems across `rheology.nim`, `pbf_solver.nim`, `multiphysics_world.nim`, and `tests/test_slice20.nim` (all 20 test suites passing under Debug, Release ARC, and Release ORC; `(allocCount: 0, deallocCount: 0)`; bitwise `ser==T1==T4==T8`).
- Upgraded, validated, and checked in `universal-rheology3d-nim` (v1.1.0), `universal-pbf-fluid3d-nim` (v1.5.0), and `universal-fluid-coupling3d-nim` (v1.3.0).

### Next Queue (Cycle 80+ -> Build Slice 21 Candidates)
- **Thermal buoyancy (Boussinesq / variable-density natural convection) & Marangoni thermocapillary surface flow** (Rayleigh–Bénard / differentially-heated cavity benchmark).
- **3D MLS-MPM (Moving Least Squares Material Point Method)** elastoplastic continuum module (snow, sand, metal, Neo-Hookean/Drucker-Prager/von Mises) coupled into `MultiPhysicsWorld`.
- **SIMD / Multi-threaded Performance Benchmark Suite & Hot-Path Profiling** across Rigid, Articulation, Soft, PBF Fluid, and Coupled MultiPhysics scenes.

### Archived Plan: Cycle 79 (Slot 3 — Build Slice 20 Implementation)
- Implement frozen Slice 20 spec across `src/nim_physics/fluid/{rheology,pbf_solver,multiphysics_world}.nim` and `tests/test_slice20.nim`.
- Verify all 20 `nimble test` suites (`MV-1..4`, `DG-1..2`, `TH-1..3` + all 19 existing suites) across `float32`/`float64`, Debug/Release, ARC & ORC with `0.00 allocs/step` and bitwise-exact `T=1..8`.
- Upgrade, validate, and check in Cartograph widgets: `universal-rheology3d-nim` v1.1.0, `universal-pbf-fluid3d-nim` v1.5.0, and `universal-fluid-coupling3d-nim` v1.3.0.

## Done: Cycle 80 (Slot 0) — Thermal Buoyancy & Conservative Marangoni Thermocapillary Flow (`081-thermal-buoyancy-and-marangoni-thermocapillary-sph.md`)

- Synthesized Boussinesq / variable-density thermal expansion natural convection (de Vahl Davis 1983, Rayleigh–Bénard, Brunt–Väisälä) and single-phase SPH Marangoni flow (Bierwisch 2021 CSF vs Lafaurie/Hu–Adams/Adami Conservative CSS).
- Empirically verified on Nim 2.4.4 (`f64` & `f32`, ARC, `-ffp-contract=off`): discrete $\Xi_1 = 1.0017$ (vs continuum $2.0$), Conservative CSS `1.02%` error on Bierwisch $-10\text{ Pa}$ traction with `3.05e-19 N` droplet momentum conservation (16 orders of magnitude better than CSF), dynamic Marangoni basin eddy (`0.12%` f32/f64 parity), and settled differentially-heated natural convection vs stable stratification (`Lz = -6.31e-4` vs `-7.21e-16`).
- Audited Cartograph: planned v1.2.0 upgrade for `universal-rheology3d-nim` and v1.6.0 for `universal-pbf-fluid3d-nim`.

## Done: Cycle 81 (Slot 1) — Free-Surface Thermal BCs, Thermal Expansion & Coupled Fluid–Rigid Marangoni (`082-thermal-surface-bcs-and-coupled-thermal-multiphysics.md`)

- Synthesized Bierwisch (2021) §2.2.4 / §3.8–3.9 free-surface thermal BCs (Robin convection, Newton-linearized Stefan–Boltzmann $T^4$ radiation, imposed heat flux) embedded directly as purely diagonal, strictly-SPD additions inside our existing $\Delta T$-PCG + Voller–Prakash Newton–Picard solver, reusing the boundary-masked $\nabla 1_i$ surface-delta vector from Marangoni.
- Empirically verified on Nim 2.4.4 (`f64` & `f32`, ARC, `-ffp-contract=off`): unified $\delta_i = 2|\nabla 1_i|/\Xi_1$ (`0.169%` area accuracy, `7.87e-15` f64 wall masking), §3.8 Robin plate ($L_2 = 1.32\%$ at $L/\Delta x=16$), §3.9 flux (`0.0412 K`), lumped radiation (`0.060%`), stiff $\Delta t=50\text{ s}$ stability (explicit `-2940.9 K` vs implicit `1249.47 K`), solidification enthalpy conservation (`7.47e-16` f64), and caught 3 key implementation traps (`f32` scaled Newton tolerance, geometric $V_b = \psi_b / \rho_{0,\text{ref}}$ in `tbkThermalExpansion` fixing `+16.69% -> +11.59%`, and non-central $O(h)$ CSS torque on asymmetric rigid bodies alongside exact `1.89e-19 N` linear momentum).
- Audited Cartograph: consolidated Slice 21 upgrade plan for `universal-rheology3d-nim` (v1.2.0), `universal-pbf-fluid3d-nim` (v1.6.0), and `universal-fluid-coupling3d-nim` (v1.4.0).

## Done: Cycle 82 (Slot 2) — Build Slice 21 Pre-Flight Spec Freeze (`083-slice21-preflight.md`)

- Audited live `rheology.nim`, `pbf_solver.nim`, and `multiphysics_world.nim`, catching 11 concrete integration traps (most critically: reconciling the Cycle 80 two-surface vs Cycle 81 single-surface 2× factor to unified $\delta_i = 2|\nabla 1_i|/\Xi_1$, and deriving symmetric volume-fraction Pass B for `tbkThermalExpansion` cutting non-uniform droplet `|dP|` from `2.098e-04` to `4.277e-19` f64 / `2.579e-10` f32).
- Verified combined end-to-end Nim prototype (`vault/prototypes/cycle82_slice21_preflight_proto.nim`) on Nim 2.4.4 (`f64` & `f32`, ARC, `-ffp-contract=off`): single-free-surface area err `0.239%`, exact `T=1==T=4` bitwise hashes, coupled fluid–rigid CSS Marangoni `|sum F| = 2.777e-18 N` (`f64`) / `1.948e-09 N` (`f32`), and 2-iter radiation Newton–Picard convergence with exact `f32`/`f64` `T_mean` parity.
- Froze Build Slice 21 APIs, `TB-1..3` / `MG-1..4` / `TBC-1..4` verification gates, and Cartograph upgrade plan (`universal-rheology3d-nim` v1.2.0, `universal-pbf-fluid3d-nim` v1.6.0, `universal-fluid-coupling3d-nim` v1.4.0).

### Next: Cycle 83 (Slot 3 — Build Slice 21 Implementation)
- Implement frozen Slice 21 vertical slice into `src/nim_physics/fluid/{rheology,pbf_solver,multiphysics_world}.nim` and `tests/test_slice21.nim`.
- Run full `nimble test` across `f64` & `f32`, ARC & ORC, verifying all `TB-1..3`, `MG-1..4`, `TBC-1..4` gates, `0.00 allocs/step`, and `T=1==T=4` bitwise determinism.
- Upgrade, validate (`cartograph validate`), and check in (`cartograph checkin`) `universal-rheology3d-nim` v1.2.0, `universal-pbf-fluid3d-nim` v1.6.0, and `universal-fluid-coupling3d-nim` v1.4.0.

## Done: Cycle 83 (Slot 3) — Build Slice 21 (Thermal Buoyancy, Conservative CSS Marangoni & Free-Surface Thermal BCs)

Verified in `084-slice21-build-results.md`:
- Implemented frozen Slice 21 vertical slice in `src/nim_physics/fluid/{rheology,pbf_solver,multiphysics_world}.nim` and `tests/test_slice21.nim`.
- All 22 `nimble test` suites pass (`exitCode = 0`); `tests/test_slice21.nim` passes all `TB-1..3`, `MG-1..4`, `TBC-1..4`, and cross-precision parity gates across `f64` & `f32`, Release ARC & ORC, with `(0, 0)` steady-state heap allocations and bitwise-exact `ser==T1==T4` hashes.
- Validated and checked in Cartograph `universal-rheology3d-nim` v1.2.0, `universal-pbf-fluid3d-nim` v1.6.0, and `universal-fluid-coupling3d-nim` v1.4.0.

### Next: Cycle 84 (Slot 0 — Research)
- Pick next architectural bottleneck for Slice 22: (a) multi-phase thermal & interfacial Marangoni / latent-heat coupling across distinct fluid species, (b) mushy-zone Carman–Kozeny Darcy–Brinkman porous drag & alloy solidification coupling, or (c) adaptive thermal/capillary CFL time-stepping integrated with PBF & multiphysics substeps.

## Done: Cycle 84 (Slot 0) — Multi-Phase Thermal Conduction & Liquid–Liquid Interfacial Marangoni (`085-multiphase-thermal-and-interfacial-marangoni.md`)

- Verified multi-phase Cleary–Monaghan conduction across 10:1 $k$, 5:1 $\rho$, 8:1 $c_p$ composite slab (`relL2 = 1.94%`, `f64` & `f32`) and mixed latent-heat enthalpy conservation (`0.000e+00`).
- Formulated and empirically verified Hu & Adams (2006) volume-weighted multi-phase interfacial Conservative CSS ($P\times P$ symmetric $\sigma_{\alpha\beta}(T)$, two-sided $\delta = |\mathbf{g}^{(\alpha\beta)}|/\Xi_1$ with no factor of 2), catching a **72.7% 10:1 density-ratio error** in mass-weighted CSS (`marangoniFluidForceWorker`) and verifying density-ratio invariance (`9.24%` Laplace at both 1:1 and 10:1), 3D droplet Marangoni traction (`-2.342e-02` vs `-2.714e-02 N`), and 3-phase triple-junction momentum conservation (`1.77e-18 N` `f64` / `3.85e-09 N` `f32`).
- Audited Cartograph: planned Build Slice 22 upgrades for `universal-rheology3d-nim` (`v1.2.0 -> v1.3.0`) and `universal-pbf-fluid3d-nim` (`v1.6.0 -> v1.7.0`).

### Next: Cycle 85 (Slot 1 — Build Slice 22 Research Part B)
- Research & prototype **Mushy-Zone / Porous-Media Carman–Kozeny Darcy–Brinkman Drag** (implicit momentum damping in solidifying alloys + two-way porous drag on dynamic solids) and **Thermal / Capillary / Buoyancy / Darcy Adaptive CFL Controller** integration into `computeCflSubsteps`.

## Done: Cycle 85 (Slot 1) — Mushy-Zone Carman–Kozeny Darcy–Brinkman Drag & Multi-Physics Adaptive CFL (`086-mushy-darcy-brinkman-and-multiphysics-cfl.md`)

- Derived and empirically verified cancellation-free Citardauq Backward-Euler Darcy–Forchheimer solver (`implicit_resid <= 8.33e-16` f64 / `4.80e-07` f32, terminal velocity `relErr = 1.368e-15` f64 / `8.395e-07` f32) and Brent–Voller–Reid Carman–Kozeny mushy-zone arrest ($A_{\text{mush}} = 1.6\times 10^6$, `f32` finite up to $A_{\text{mush}} = 10^8$).
- Caught and fixed a **19.9%–42.6% operator-splitting error** in Darcy–Brinkman channel flow by embedding $+\Delta t\,\alpha_D$ monolithically into the implicit viscosity PCG diagonal (`0.033%–0.447%` 1D $L_2$, `9.08%–10.00%` vs `26.6%–33.4%` 3D SPH, fewer `f32` PCG iterations, zero CFL penalty).
- Verified momentum- and angular-momentum-conserving two-way porous fluid–rigid drag (sequential GS and parallel-safe count-scaled Jacobi: `|dP| <= 7.12e-14`, `|dL| <= 7.44e-15` f64, `dE <= 0` even at $m_f = 5 M_B, \Delta t\alpha_D = 100$).
- Verified Brackbill–Morris capillary / Marangoni / buoyancy adaptive CFL (`max|eta|/eta0 = 1.039` vs `6.225e+18` advective-only blowup, identical `nSub` across `f64`/`f32`).
- Audited Cartograph: planned Slice 22 upgrades for `universal-rheology3d-nim` (`v1.3.0`), `universal-pbf-fluid3d-nim` (`v1.7.0`), and `universal-fluid-coupling3d-nim` (`v1.5.0`).

### Next: Cycle 86 (Slot 2 — Build Slice 22 Pre-Flight Spec Freeze)
- Audit live `rheology.nim`, `pbf_solver.nim`, and `multiphysics_world.nim` for integration traps across Note 085 (multi-phase thermal & Hu–Adams interfacial CSS Marangoni) + Note 086 (monolithic Darcy–Brinkman, two-way porous rigid drag, and multi-phase capillary/Marangoni/buoyancy CFL).
- Freeze exact public APIs, scratch buffers, `MPT-1..2`, `IM-1..3`, `DB-1..3`, `CFL-1` invariant gates, and Cartograph upgrade specs for Cycle 87 (Slot 3) implementation.

## Done: Cycle 86 (Slot 2) — Build Slice 22 Pre-Flight Spec Freeze (`087-slice22-preflight.md`)

- Audited live `rheology.nim`, `pbf_solver.nim`, `multiphysics_world.nim`, and `src/nim_physics.nim`; caught 18 integration traps (live free-surface CSS blind to immersed liquid–liquid interfaces: droplet `sum|F_live| = 0`; mass-weighted CSS `64.61%` Laplace error at 10:1 density ratio; mass-scaled fluid–solid CSS wall reaction; factor-2/per-phase colour-gradient coexistence; `hasActiveMarangoni()` requires `sigmaT != 0`; SPH-volume definition; `FluidPhaseDef` zero-initialised thermal defaults; disabled thermal phase is an insulator; single scalar wall conductivity; `liquidFrac = 1` for non-latent phases; Darcy skipped when no rheology is active; `scratch.rho` vs phase rest density in `alpha_D`; operator splitting `33.6%/42.6%`; per-body `N_B`; parallel output aliasing and three separate CFL implementations).
- Combined prototype `vault/prototypes/cycle86_slice22_preflight_proto.nim` run for `f64`/`f32`, ARC/ORC (identical output): Hu–Adams interfacial Laplace `11.50%` at both density ratios; live multi-phase slab L2 `1.1551e-05` (`f64`) / `6.2490e-04` (`f32`); mixed latent `|dH|/H` `1.576e-15` / `2.084e-08`; monolithic Brinkman `0.067%`/`0.310%`; porous drag `|dP| <= 1.526e-15` (`f64`); CFL `nSub` parity `[3, 2, 4, 2, 1]`; combined T7 `ser == T1 == T4 == T8` bitwise with `0` allocs.
- Froze Slice 22 APIs, scratch buffers, substep ordering, gates `MPT-1..2`, `IM-1..3`, `DB-1..3`, `CFL-1`, `REG-1`, `DET-1`, and Cartograph upgrades.
- Deferred: per-side/per-wall `staticBoundaryConductivity` (single scalar today).

### Next: Cycle 87 (Slot 3 — Build Slice 22 Implementation)
- Implement Note 087 frozen spec in `rheology.nim`, `pbf_solver.nim`, `multiphysics_world.nim`; add `tests/test_slice22.nim` with gates `MPT-1..2`, `IM-1..3`, `DB-1..3`, `CFL-1`, `REG-1`, `DET-1`; run full `nimble test`; Cartograph validate + checkin `universal-rheology3d-nim` v1.3.0, `universal-pbf-fluid3d-nim` v1.7.0, `universal-fluid-coupling3d-nim` v1.5.0; write `088-slice22-build-results.md`. Tidy up first, then commit locally (no push).

## Done: Cycle 87 (Slot 3) — Build Slice 22 Implementation (`088-slice22-build-results.md`)

- Implemented Note 087 frozen spec across `rheology.nim`, `pbf_solver.nim`, and `multiphysics_world.nim` with all 18 integration traps resolved.
- Added `tests/test_slice22.nim` (20/20 gates `MPT-1..2`, `IM-1..3`, `DB-1..3`, `CFL-1`, `DET-1` pass in `f64` & `f32`, ARC/ORC/Debug/Release, `(0, 0)` steady-state allocs, bitwise-exact `S==T1==T4==T8`); full `nimble test` passes 23/23 suites (`REG-1`).
- Upgraded, validated, and checked in Cartograph widgets: `universal-rheology3d-nim` v1.3.0, `universal-pbf-fluid3d-nim` v1.7.0, `universal-fluid-coupling3d-nim` v1.5.0.

### Follow-Up Open Questions (Post-Slice 22)
- Per-wall / per-particle `staticBoundaryConductivity` for heterogeneous crucible/furnace walls.
- Explicit Young–Laplace contact-angle normal rotation at fluid–fluid–solid triple lines.
- Extension of two-way porous Darcy–Forchheimer drag from rigid bodies to deformable soft bodies and articulations.
## Done: Cycle 88 (Slot 0) — Wetting, Young–Laplace Contact-Angle Triple-Line Dynamics & Conservative CSS Wall Adhesion (`089-wetting-contact-angle-triple-line-css.md`)

- Empirically disproved naive Brackbill/Breinlinger normal-rotation inside Conservative CSS at $h=2\Delta x$ (`90.80%–94.69%` vertical capillary lift error, non-monotonic $\sin 2\theta$, and wrong-direction drift in dynamic PBF sessile droplet) and wall-interfacial CSS with $\mathbf{\Pi}_b=\mathbf{0}$ (`79%` cut-plane stress loss).
- Derived and verified **Jacobian-Exact Triple-Line Young–Laplace Force (`TL-CSS`)** using un-normalized wall tangent $\mathbf{t}_{\text{raw}} = \hat{\mathbf{n}}_{\text{out}} - (\hat{\mathbf{n}}_{\text{out}}\cdot\hat{\mathbf{n}}_w)\hat{\mathbf{n}}_w$ and discrete Wendland C2 ($h=2\Delta x$) constant $\Xi_{w,\text{TL}} = 0.212020$: `0.88%` capillary lift error across $30^\circ..150^\circ$ (`0.00%` at $90^\circ$) in `f64` & `f32`, `0.88%` multi-phase liquid–liquid–solid error invariant across `1:1` & `5:1` density ratios, monotonic dynamic PBF sessile droplet spreading/beading, and exact dynamic-wall momentum conservation (`|dP|=2.876e-22 N*s`, `|dL|=2.932e-23 N*m*s` in `f64`; `1.970e-13` / `2.887e-15` in `f32`).
- Audited Cartograph: planned Build Slice 23 upgrades for `universal-rheology3d-nim` (`v1.3.0 -> v1.4.0`), `universal-pbf-fluid3d-nim` (`v1.7.0 -> v1.8.0`), and `universal-fluid-coupling3d-nim` (`v1.5.0 -> v1.6.0`).

## Done: Cycle 89 (Slot 1) — Heterogeneous Thermal Walls & Deformable/Articulated Porous Darcy–Forchheimer Drag (`090-heterogeneous-thermal-walls-and-deformable-porous-drag.md`)

- **Heterogeneous Thermal Walls:** Designed per-boundary-particle $k_b$, $T_b$, adiabatic $k_b=0$, pairwise harmonic series Robin–Cleary conductance $G_{ib}^{\text{eff}}=(1/G_{ib}^{\text{cond}}+1/G_{ib}^{\text{rob}})^{-1}$ (`0.00%–0.73%` $T_{\text{end}}$ error across $\text{Bi}\in[0.1,10^4]$ vs `2.50%` direct pinning), and calibrated imposed wall flux ($\Xi_{w,\text{flux}}=0.491153$, $\Xi_{\text{iso}}=0.592824$, `0.000%` power error). Caught live hidden trap: `applyCoupledThermalImplicitPcg` currently omits static thermal walls when `enableSolidThermalCoupling` is active.
- **Two-Way Porous Darcy–Forchheimer Drag for Soft Bodies & Articulations:** Proved and verified per-vertex-$N_v$ Jacobi for XPBD `SoftBody[T]` (`|dP|=1.832e-15`, strictly monotonic $\Delta E<0$ vs unscaled Jacobi explosion `+1.166e+23 J`) and per-articulation-$N_a$ Jacobi for Featherstone `Articulation[T]` (empirically proving per-link $N_{a,l}$ injects `+2.841 J` via $\mathbf{H}_a^{-1}$ cross-link coupling, whereas per-articulation $N_a$ is unconditionally monotonic `-0.120 J` with `|dP|=9.155e-16`, `|dL|=3.103e-17` f64 and single $O(n_L)$ ABA flush).
- **Cartograph Audit:** Confirmed no duplicate widgets; Build Slice 23 will upgrade `universal-rheology3d-nim` (`v1.3.0 -> v1.4.0`), `universal-pbf-fluid3d-nim` (`v1.7.0 -> v1.8.0`), and `universal-fluid-coupling3d-nim` (`v1.5.0 -> v1.6.0`).

### Done: Cycle 90 (Slot 2 — Build Slice 23 Pre-Flight Spec Freeze)
- Audited live `kernels.nim`, `rheology.nim`, `pbf_solver.nim`, and `multiphysics_world.nim`, catching 12 integration traps — most critically a 4× `cGradW` calibration correction (`XiWallTripleLineWendlandC2: 0.212020 -> 0.848080`), verifying `XiWallFlux = 0.491153` / `0.592824` on live `kernels.nim`, fixing `sortStaticBoundariesMortonInternal` for per-static-boundary thermal arrays, unifying static thermal walls in `applyCoupledThermalImplicitPcg`, and pre-flushing `artLinkImp` before articulation porous drag.
- Verified combined prototype (`vault/prototypes/cycle90_slice23_preflight_proto.nim`) across `f64`/`f32` × ARC/ORC: T1 `0.877%` Jurin & `4.34e-19` Slab==CSR, T2 `0.877%` 1:1 & 5:1 multiphase (`bal=2.60e-18`), T3 `|dE|/E=6.56e-16` coupled fluid+solid+het-wall, T4/T5 monotonic `dE<0` soft/articulation porous drag (`|dP|<=3.67e-15`), T6 bitwise `S==T1==T4==T8` & `(0, 0)` allocs.
- Froze Slice 23 public APIs, `WET-1..4 / HTW-1..3 / DPD-1..2 / REG-1 / DET-1` gates, and Cartograph upgrade plan (`rheology3d` v1.4.0, `pbf-fluid3d` v1.8.0, `fluid-coupling3d` v1.6.0) in `vault/091-slice23-preflight.md`.

### Done: Cycle 91 (Slot 3 — Build Slice 23 Implementation)
- Shipped Build Slice 23 across `rheology.nim`, `pbf_solver.nim`, `multiphysics_world.nim`, `src/nim_physics.nim`, and `tests/test_slice23.nim`; recorded full measurements in `vault/092-slice23-build-results.md`.
- All 24/24 `nimble test` suites (459 `[OK]`, 0 failures) and all 11 Slice 23 gates (`WET-1..4`, `HTW-1..3`, `DPD-1..2`, `REG-1`, `DET-1`) pass across `f64`/`f32` × Debug/Release × ARC/ORC with `(0, 0)` steady-state allocations and bitwise-exact `S==T1==T4==T8` hashes (`0x4fe538fcf9016f0e` f64 / `0x47b8eb50eeff5309` f32).
- Upgraded, validated, and checked in Cartograph widgets `universal-rheology3d-nim` `v1.4.0`, `universal-pbf-fluid3d-nim` `v1.8.0`, and `universal-fluid-coupling3d-nim` `v1.6.0`.

### Next: Cycle 92+ (Slot 0 — Build Slice 24 Research Candidates)
1. **Dynamic Contact-Angle Hysteresis & Thermocapillary Wetting:** Advancing/receding contact-angle hysteresis (`thetaAdv > thetaRec`), Cox–Voinov velocity-dependent contact angle, and temperature-dependent `sigma0(T)` / `thetaEq(T)` coupling.
2. **Heterogeneous Dynamic Thermal Boundaries & Conjugate Solid–Solid Conduction:** Extending per-sample `k_b, h_b, q''_b` to dynamic rigid/soft/articulation boundary surfaces and direct solid–solid contact thermal conductance.
3. **Anisotropic Porous Media & Deformable Porosity Feedback:** Permeability tensor `K(J)` coupled to local soft-body volumetric strain `J = det(F)` (poroelastic consolidation / sponge squeezing).

## Done: Cycle 92 (Slot 0) — Dynamic Contact-Angle Hysteresis, Cox–Voinov & Thermocapillary Wetting (`093-dynamic-wetting-hysteresis-cox-voinov-thermocapillary.md`)

- Proved via Divergence Theorem and verified empirically (`vault/prototypes/cycle92_dynamic_wetting_proto.nim`) that geometric `g1` clips apparent contact angles at `90°` (`-60°` at `150°`) at `h=2 dx`, and wetted-wall subtraction still clips at `102°`.
- Derived and verified unified velocity-regularized hysteresis (`thetaRec <= thetaEq <= thetaAdv`, scale `uHys`), Cox–Voinov dynamic contact angle (`theta_d^3 = theta_hys^3 + 9*Lambda*Ca` with Landau–Levich clamp), unconditionally passive secant damping (`strictlyMono=true` up to `gamma=500` vs explicit explosion `-223.5 m/s`), and thermocapillary wetting (`sigma(T)` + `thetaEq(T)` + Brzoska critical threshold).
- Verified `0.877%` Furmidge retention across hydrophilic `[30°,70°]`, mixed `[50°,110°]`, and hydrophobic `[100°,150°]` windows, `0.88%` thermocapillary accuracy across all thermal modes, and exact Galilean & dynamic-wall momentum conservation (`0.000e+00`) in `f64` & `f32`.
- Audited Cartograph: planned Build Slice 24 upgrades for `universal-rheology3d-nim` (`v1.4.0 -> v1.5.0`), `universal-pbf-fluid3d-nim` (`v1.8.0 -> v1.9.0`), and `universal-fluid-coupling3d-nim` (`v1.6.0 -> v1.7.0`).

### Next: Cycle 93 (Slot 1 — Build Slice 24 Research)
- Research **Heterogeneous Dynamic Thermal Boundaries & Conjugate Solid–Solid Contact Conduction** (extending per-sample `k_b, h_b, q''_b` to dynamic rigid/soft/articulation boundary samples and direct solid–solid thermal contact conductance) and/or **Anisotropic Porous Media & Deformable Porosity Feedback `K(J)`**.

## Done: Cycle 93 (Slot 1) — Heterogeneous Dynamic Thermal Boundaries & Conjugate Solid–Solid Contact Conduction (`094-heterogeneous-dynamic-thermal-and-solid-contact-conduction.md`)

- Designed per-sample heterogeneous dynamic thermal boundaries (`k_b`, adiabatic `k_b=0`, harmonic Robin `h_b`, imposed flux `q''_b`, rotated outward normal `n_b`) + solid internal heat source `Q_s` (W) across `Rigid`, `SoftBody`, and `Articulation` links, verified rotationally invariant (`0.0001%` interior `A_eff` error at `rotQ = 1.13 rad`, exact `0.000e+00` adiabatic conductance).
- Derived and verified three solid–solid thermal contact conductance kernels (`tccConstant`, Cooper–Mikic–Yovanovich 1969 plastic `F_n^0.95`, Holm/Batchelor–O'Brien Hertzian `F_n^(1/3)`) inside monolithic SPD `applyCoupledThermalImplicitPcg` supporting both dry mode (`nf = 0`) and 4-domain wet mode (`Fluid + Rigid + Soft + Articulation`).
- Caught and solved the subadditive contact-point aggregation trap (`4x–20x` constant and `2.52x–7.37x` Hertzian inflation for `Nc = 4, 20`) via canonical pair-aggregated `solidThermalEdges` summing `F_n = sum(J_n)/dt` per unique solid pair before conductance evaluation.
- Verified empirically (`vault/prototypes/cycle93_dynamic_thermal_and_contact_proto.nim`) across `f64` & `f32`: exact BE 2-body equilibration, 10-body stiff chain (`dt*G/C~1000`, `|dE|/E0 = 0.000e+00` f64 / `5.05e-07` f32), exact dynamic-to-isothermal contact, and 4-domain monolithic conservation (`|dE - dt*Qs|/E0 <= 3.75e-16` f64 / `1.01e-07` f32).
- Audited Cartograph: confirmed no duplicate widgets; Build Slice 24 upgrades `universal-rheology3d-nim` (`v1.4.0 -> v1.5.0`), `universal-pbf-fluid3d-nim` (`v1.8.0 -> v1.9.0`), and `universal-fluid-coupling3d-nim` (`v1.6.0 -> v1.7.0`).

### Next: Cycle 94 (Slot 2 — Build Slice 24 Pre-Flight Spec Freeze)
- Audit live `rheology.nim`, `pbf_solver.nim`, `soft/coupling.nim`, and `multiphysics_world.nim` for integration traps, build and verify a combined Slice 24 pre-flight prototype (Dynamic Wetting Hysteresis/Cox–Voinov/Thermocapillary + Heterogeneous Dynamic Thermal Walls & Solid–Solid Contact Conduction), and freeze exact public APIs, `DWET-1..4 / DTW-1..2 / SCC-1..3 / REG-1 / DET-1` test gates, and Cartograph upgrade plan in `vault/095-slice24-preflight.md`.
- Deferred to Slice 25+: **Anisotropic Porous Media & Deformable Porosity Feedback `K(J)`**.

## Discovered in Cycle 94 (Slot 2 — Build Slice 24 Pre-Flight)
- Audited live `dynamics/world.nim`, `soft/coupling.nim`, `fluid/pbf_solver.nim`, and `fluid/multiphysics_world.nim`, catching **9 integration traps** (critical: `w.cache.endFrame()` swaps `curr -> prev` so live Rigid–Rigid impulses live in `w.cache.prev` scaled by $h_{\text{rigid}} = \text{subDt}/\max(1, w.\text{cfg.substeps})$; `SoftRigidScratch` is reused across soft bodies and lacked `normalImpulse`; `applyCoupledThermalImplicitPcg` exited early when `nf == 0`).
- Verified `vault/prototypes/cycle94_slice24_preflight_proto.nim` directly against live `src/nim_physics` in `float64` & `float32` across `ARC SSE2 == ARC AVX2 == ORC SSE2` (100% bitwise identical).
- **Ready for Cycle 95 (Slot 3 — Build Slice 24):** Execute frozen spec in `vault/095-slice24-preflight.md`, pass all `nimble test` suites + `tests/test_slice24.nim` (`DWET-1..4`, `DTW-1..2`, `SCC-1..3`, `REG-1`, `ALLOC-1`, `DET-1`), and upgrade/validate/check in Cartograph widgets `universal-rheology3d-nim` (`v1.5.0`), `universal-pbf-fluid3d-nim` (`v1.9.0`), and `universal-fluid-coupling3d-nim` (`v1.7.0`).

## Done: Cycle 95 (Slot 3) — Build Slice 24

Implemented dynamic wetting (Furmidge hysteresis, Cox–Voinov with passive secant damping, thermocapillary $\sigma(T)/\theta(T)$, moving-wall Galilean invariance) and heterogeneous dynamic thermal walls + conjugate solid–solid contact conduction (CMY/Hertz/constant, `heatSourceW`, dry & 4-domain wet monolithic PCG). Verified all 25 `nimble test` suites (481 `[OK]`, 0 failures) and `tests/test_slice24.nim` (11 gates across Debug/Release ARC/ORC `f32`/`f64`, `(0, 0)` steady-state allocs, bitwise `S==T1==T4==T8` determinism). Upgraded, validated, and checked in Cartograph `universal-rheology3d-nim` (v1.5.0), `universal-pbf-fluid3d-nim` (v1.9.0), and `universal-fluid-coupling3d-nim` (v1.7.0). Recorded in `096-slice24-build-results.md`.

### Next: Cycle 96 (Slot 0 — Build Slice 25 Research)
- Primary candidate: **Anisotropic Porous Media (SPD Tensor Permeability `K`) & Deformable Porosity Feedback `K(J)` (Kozeny–Carman)**.
- Companion candidate: **Frictional Heating at Solid–Solid Contacts (Blok/Charron heat partitioning)** coupled into `applyCoupledThermalImplicitPcg`.

## Done: Cycle 96 (Slot 0) — Anisotropic Porous Media (SPD Tensor Permeability K) & Deformable Porosity Feedback K(J) (`097-anisotropic-porous-tensor-and-deformable-porosity.md`)

- Formulated guaranteed-SPD anisotropic permeability $\mathbf{K} = \mathbf{Q}\operatorname{diag}(k_1,k_2,k_3)\mathbf{Q}^T$ with Knupp–Lage (1995) variational tensor Forchheimer ($\mathbf{G} = \mathbf{K}^{-1/3}$, strictly convex $C^2$ potential, exact SPD Hessian) coupled to full $3\times 3$ SPD reduced mass $\mathbf{M}_{\text{eff}} = \mathbf{W}_{\text{eff}}^{-1}$ across Rigid, Soft, and Articulation links (`artKDiag`).
- Caught and solved two numerical traps: (1) linear-Darcy Newton stalling under Forchheimer dominance -> fixed via exact 1D Citardauq ray initialization (exact in 0 Newton steps for isotropic, $\le 7\text{–}9$ iters up to $k_1/k_2 = 10^6$); (2) `float32` Cholesky conditioning loss at $k_1/k_2 = 10^6$ (`9.285e-02`) -> fixed via `float64`-promoted 3×3 inner kernel (`5.124e-09`, $1.8\times 10^7\times$ improvement).
- Verified deformable Kozeny–Carman & Holmes–Mow porosity feedback $K(J)$ with pore-collapse compaction guard ($J_{\min}=(1-\phi_0)/(1-\phi_{\min})$, finite even for $J < 0$), Ateshian–Weiss unimodular spatial push-forward $f(J)\hat{\mathbf{F}}\mathbf{K}_0\hat{\mathbf{F}}^T$ ($2.041\times$ uniaxial compression anisotropy), 12-sweep cyclic Jacobi 3×3 eigensolver (`1.38e-16` f64 / `7.24e-08` f32), and monolithic 3×3 Darcy–Brinkman PCG symmetry (`8.75e-16` f64) via `vault/prototypes/cycle96_anisotropic_porous_proto.nim`.
- Audited Cartograph: no duplicate widgets exist; Build Slice 25 will extend `universal-rheology3d-nim` (v1.6.0), `universal-pbf-fluid3d-nim` (v1.10.0), and `universal-fluid-coupling3d-nim` (v1.8.0).

### Next: Cycle 97 (Slot 1 — Build Slice 25 Research)
- Research **Frictional Heating at Solid–Solid Contacts (Blok/Charron heat partitioning)** coupled into `applyCoupledThermalImplicitPcg` (companion slice for Build Slice 25), verifying mechanical-to-thermal energy conservation ($\Delta E_{\text{mech}} + \Delta E_{\text{therm}} = 0$) across Rigid–Rigid, Rigid–Soft, Rigid–Articulation, and Soft–Articulation contacts.

## Done: Cycle 97 (Slot 1) — Frictional Heating at Solid–Solid Contacts & Heat Partitioning (`098-frictional-heating-and-heat-partitioning.md`)

- Proved and verified **Exact Signed Midpoint Telescoping** ($\Delta Q_t = -\frac{1}{2}(\mathbf{v}_t^- + \mathbf{v}_t^+)\cdot \Delta\mathbf{J}_t$) across warm-start, Gauss–Seidel iterations, and multi-substep solves: `0.000e+00` 1-step/10-step/warm-start error (vs `100%` naive post-solve loss, `2x` naive pre-solve overheat, and `44.0%` per-iteration clamp error), `1.669e-16` 3D spin+slide Rigid–Rigid error, `2.91e-16` / `1.53e-16` Rigid–Soft positional/impulse error, and caught an **8.30%** off-diagonal $k_{12}$ articulation error solved by post-impulse midpoint evaluation.
- Derived and verified cancellation-free **Blok (1937) / Tian–Kennedy (1994)** Peclet partitioning $R_i = \sqrt{k_i^2 + \frac{2}{\pi}|v_i|a e_i^2}$ alongside `fhpEqual`, `fhpConductivity`, and **Charron (1943)** effusivity `fhpCharron` (exact $Pe\to 0$ and $Pe\to\infty$ limits, adiabatic insulator $\beta=1$, pin-on-disk `0.008795`, and coupled $G_c\in[0,10^6]$ BE solve `dT_err <= 9.24e-14`, `E_cons <= 3.46e-13` f64) via `vault/prototypes/cycle97_frictional_heating_proto.nim`.
- Audited Cartograph: no duplicate widgets exist; Build Slice 25 will extend `universal-rheology3d-nim` (v1.6.0), `universal-pbf-fluid3d-nim` (v1.10.0), and `universal-fluid-coupling3d-nim` (v1.8.0).

### Completed: Cycle 98 (Slot 2 — Build Slice 25 Pre-Flight Spec Freeze, `099-slice25-preflight.md`)
- Audited live `rheology.nim`, `pbf_solver.nim`, `dynamics/solver.nim`, `dynamics/solver_simd.nim`, `dynamics/world.nim`, `soft/coupling.nim`, and `multiphysics_world.nim`, catching 8 integration traps (including `f32` principal-tensor promotion cutting $SO(3)$ error 23,500× to `7.980e-08`, `solver_simd.nim` Wide4 `frictionEnergyJ`, `applyMonolithicViscousPcg` L2434/L2620 `darcyAlphaTensor`, `SolidThermalEdge` `sweepSpeedA/B` swap/merge, and dry/`tccNone` thermal PCG gating).
- Verified live combined prototype `vault/prototypes/cycle98_slice25_preflight_proto.nim` in `-d:release --mm:arc` across `float64` & `float32`; froze exact APIs, `APOR-1..4 / FHEAT-1..3 / REG-1 / ALLOC-1 / DET-1` gates, and Cartograph widget upgrades (`universal-rheology3d-nim v1.6.0`, `universal-pbf-fluid3d-nim v1.10.0`, `universal-fluid-coupling3d-nim v1.8.0`).

### Next: Cycle 99 (Slot 3 — Build Slice 25 Implementation, Verification & Cartograph Check-In)
- Implement frozen Build Slice 25 spec from `vault/099-slice25-preflight.md` across `rheology.nim`, `pbf_solver.nim`, `dynamics/solver.nim`, `dynamics/solver_simd.nim`, `dynamics/world.nim`, `soft/coupling.nim`, and `fluid/multiphysics_world.nim`.
- Add `tests/test_slice25_aniso_porous_friction_heat.nim` covering `APOR-1..4`, `FHEAT-1..3`, `REG-1`, `ALLOC-1`, `DET-1` in both `float64` and `float32`; run full `nimble test` and verify 100% pass.
- Upgrade, validate, and check in Cartograph widgets `universal-rheology3d-nim v1.6.0`, `universal-pbf-fluid3d-nim v1.10.0`, and `universal-fluid-coupling3d-nim v1.8.0`; record build results in `vault/100-slice25-build-results.md`.

## Done: Cycle 99 (Slot 3) — Build Slice 25 (Anisotropic SPD Porous Media, Deformable Porosity K(J) & Frictional Heating)

Recorded in `100-slice25-build-results.md`:
- Implemented frozen Build Slice 25 spec across `src/nim_physics/fluid/{rheology,pbf_solver,fluid_multiphysics,multiphysics_world}.nim`, `src/nim_physics/dynamics/{solver,solver_simd}.nim`, and `src/nim_physics/soft/coupling.nim`, plus `tests/test_slice25_aniso_porous_friction_heat.nim` (722 lines).
- Verified all gates (`APOR-1..4`, `FHEAT-1..3`, `REG-1`, `ALLOC-1`, `DET-1`) in both `float64` and `float32`: `APOR-1` `maxSO3Err = 3.581e-12` (f64) / `7.980e-08` (f32) up to $k_1/k_2=10^6$; `FHEAT-1` Rigid–Rigid First-Law `<= 4.16e-16` (f64) / `<= 4.13e-07` (f32) across `soCanonical/soColoredScalar/soColoredSimd`; `(0, 0)` steady-state allocs in ARC & ORC; bitwise-exact `S==T1==T4==T8==ARC==ORC==AVX2` (`0x0d9061ce7c57e692` f64, `0xcafbe8747ed0f376` f32); full `nimble test` **26/26 suites, 513 `[OK]`** passing.
- Upgraded, validated, and checked in Cartograph widgets `universal-rheology3d-nim` v1.6.0, `universal-pbf-fluid3d-nim` v1.10.0, and `universal-fluid-coupling3d-nim` v1.8.0.

### Next: Cycle 100 (Slot 0 — Research)
- Pick the next focused architectural question for Build Slice 26: (1) Surface-to-surface gray-body radiative view-factor exchange inside monolithic thermal PCG, (2) Temperature-dependent friction $\mu(T)$ & thermal softening thermomechanical feedback, or (3) Two-way porous capillary imbibition / unsaturated Richards-equation saturation.

## Done: Cycle 100 (Slot 0) — Gray-Body Radiative Enclosure Exchange inside Monolithic Thermal PCG (`101-graybody-radiative-enclosure-exchange.md`)

- Formulated and verified singularity-free symmetrized Gebhart–Oppenheim gray-body exchange $\mathbf{W} = \mathbf{E}(\mathbf{S}+\mathbf{S}\mathbf{R}^{1/2}\mathbf{M}^{-1}\mathbf{R}^{1/2}\mathbf{S})\mathbf{E}$ (`float64`-promoted SPD Cholesky) across infinite parallel plates (`1.513e-15` f64 / `7.854e-08` f32), concentric spheres (`3.744e-15` / `3.795e-07`), perfect mirrors ($\varepsilon=0$, `0.000e+00` / `2.980e-08`), and 6-face cubes ($\varepsilon \in [10^{-4}, 1.0]$), plus Howell C-41/C-11/C-14 analytical view factors and zero-preserving Sinkhorn–Knopp reciprocity/closure projection.
- Caught and solved 4 monolithic SPD thermal PCG traps in `vault/prototypes/cycle100_graybody_radiation_proto.nim`: (1) Secant Picard divergence (`relR=5.54e-01`) & Mean-Tangent stalling on stiff hot-foil shocks -> cured by **Symmetric Max-Tangent Majorant** $4\sigma W_{ij}\max(T_i,T_j)^3$ (7–19 iters, exact per-iteration conservation `<= 4.98e-16` f64); (2) `f32` `T^4 - T^4` cancellation (`1.015e-02`) -> cured by `diffT4Factored` (`7.155e-09`, $1.42\times 10^6\times$ better); (3) multi-scale residual blindness -> exact Dirichlet walls; (4) stiff $\Delta t$ ULP amplification -> $D_{ii}$-normalized per-node residual.
- Audited Cartograph: no duplicate radiation/view-factor widgets exist; Build Slice 26 will extend `universal-rheology3d-nim` (v1.7.0) and `universal-fluid-coupling3d-nim` (v1.9.0).

### Next: Cycle 101 (Slot 1 — Build Slice 26 Research Part B)
- Research **Temperature-Dependent Friction $\mu(T)$ & Thermal Softening / Wear Feedback** (closing the thermomechanical loop from Slice 25 frictional heating: brake fade / ice-melting lubrication $\mu(T)$, soft-body elastic modulus softening $E(T)$, and passivity/determinism invariants across Rigid, Soft, and Articulation contacts).

## Done: Cycle 101 (Slot 1) — Temperature-Dependent Friction $\mu(T)$ & Soft-Body Thermal Softening $E(T)$ (`102-temperature-dependent-friction-and-thermal-softening.md`)

- Verified effusivity-weighted interface temperature $T_{\text{int}}$ (steel-on-ice `291.6250 K` $\to \mu=0.015001$ vs $9.7\times$-too-high bulk ice `0.145779`), overflow-safe `tfmSigmoidFade`/`tfmArrhenius`/`tfmJohnsonCook` models, and exact First-Law conservation under Slice 25 midpoint telescoping (`maxRelDE = 8.89e-15..1.02e-14` f64 / `1.33e-05..1.34e-05` f32) with $72.4\times$ stopping-distance improvement via midpoint $\mu(T^{n+1/2})$.
- Caught and solved the naive soft-body $E(T)$ cooling energy-creation trap (`+42.0401 J` spurious work on a 30%-stretched SNH tet across a $100\times$ glass transition) via exact discrete enthalpy coupling inside monolithic SPD PCG (`4` iters, `relDE = 1.264e-16` f64 / `3` iters, `0.000e+00` f32; full Helmholtz $\Psi$ also verified to `9.52e-15` / `dS=-1.24e-14`) and cured `f32` micro-tet SNH $2\times 2$ determinant overflow under $1000\times$ softening via scale normalization (`s = max(a11, a22)`).
- Audited Cartograph: no duplicate friction/wear/softening widgets exist; Build Slice 26 will upgrade `universal-rheology3d-nim` (v1.7.0), `universal-fluid-coupling3d-nim` (v1.9.0), and `universal-snh-xpbd-nim` (v1.1.0).

### Next: Cycle 102 (Slot 2 — Build Slice 26 Pre-Flight Spec Freeze)
- Audit live `rheology.nim`, `soft/{constraints,xpbd,xpbd_simd,coupling}.nim`, `dynamics/{solver,solver_simd}.nim`, and `fluid/multiphysics_world.nim` to freeze the combined Build Slice 26 spec integrating Note 101 (Surface-to-Surface Gray-Body Radiative Enclosure Exchange inside Monolithic Thermal PCG) and Note 102 (Temperature-Dependent Friction $\mu(T)$, Energy-Consistent Soft-Body Thermal Softening $E(T)$, and Passive Archard Wear Telemetry), verified by a combined live prototype and unified `RAD / TF / TS / TW / REG / ALLOC / DET` test gates.

## Discovered in Cycle 102 (Slot 2 — Build Slice 26 Pre-Flight)
- Audited live `rheology.nim`, `soft/{soft_body,constraints,xpbd,xpbd_simd,coupling}.nim`, `dynamics/{solver,world}.nim`, and `fluid/multiphysics_world.nim`, catching **9 integration traps** (including `pairFrictionOverride` for multi-contact Rigid–Rigid/Soft–Rigid $T_{\text{int}}$, thresholded `f32`-safe determinant in both `constraints.nim` and `xpbd_simd.nim`, post-Picard nonlinear commit synchronization, and zero-double-count `Q_fric/mu_eff` Archard wear).
- Verified combined live prototype (`vault/prototypes/cycle102_slice26_preflight_proto.nim`) across `f64` & `f32` and `ARC SSE2 == ARC AVX2 == ORC SSE2` (`relFirstLaw = 3.859e-16` f64 / `4.143e-07` f32, exact hashes `0xa25b4077f8c76654` / `0x66f68ee6845221cb`).
- **Ready for Cycle 103 (Slot 3 — Build Slice 26):** Execute frozen spec in `vault/103-slice26-preflight.md`, pass all `nimble test` suites + `tests/test_slice26.nim` (`RAD-1..4`, `TF-1..2`, `TS-1..2`, `TW-1`, `COUP-1`, `REG-1`, `ALLOC-1`, `DET-1`), and upgrade/validate/check in Cartograph widgets `universal-rheology3d-nim` (`v1.7.0`), `universal-snh-xpbd-nim` (`v1.1.0`), and `universal-fluid-coupling3d-nim` (`v1.9.0`).
## Discovered in Cycle 103 (Slot 3 — Build Slice 26 Completed)
- **Build Slice 26 shipped & verified:** All 27/27 `nimble test` suites (519 `[OK]`) and `tests/test_slice26.nim` (10/10 gates in `f64` & `f32`, `(0, 0)` allocs, exact `S==T1==T4==T8` ARC/ORC/AVX2 hashes `0x7fa202b78a7cc0b8` / `0xc40ac386fe8aaaa3`) pass; Cartograph `universal-rheology3d-nim` v1.7.0, `universal-snh-xpbd-nim` v1.1.0, and `universal-fluid-coupling3d-nim` v1.9.0 validated & checked in.
- **Next Research Queue (Cycles 104–106, Slot 0–2 toward Build Slice 27):**
  - **Dynamic BVH-accelerated view factors $F_{ij}(\mathbf{q}(t))$** for moving/occluding rigid & articulated enclosures (hemicube / stratified ray sampling + incremental Sinkhorn–Knopp re-projection).
  - **Thermoelastic thermal expansion $\mathbf{F}_{\text{th}}(T)$ & Gough–Joule coupling** in XPBD SNH soft bodies (energy-consistent rest-volume scaling $V_0(T)$ coupled into monolithic thermal PCG).
  - **Participating-media radiative transfer ($\kappa_a$) or phase-change boiling/evaporation mass transfer** in PBF fluid.

## Done: Cycle 104 (Slot 0 — Build Slice 27 Research Part A) — Dynamic BVH-Accelerated Radiative View Factors $F_{ij}(\mathbf{q}(t))$ (`105-dynamic-bvh-view-factors.md`)

- Audited Cartograph (`universal-dynamic-bvh3d-nim` v1.1.0, `universal-onb3d-nim` v1.0.0, `universal-rheology3d-nim` v1.7.0, `universal-fluid-coupling3d-nim` v1.9.0) and live `collision/queries.nim`; verified no duplicate QMC/view-factor ray engine exists.
- Built & verified `vault/prototypes/cycle104_dynamic_view_factors_proto.nim` across `f64`/`f32`, `ARC`/`ORC`, and `-march=native` (exact hashes `0x8DA358DFD0E837C2` f64 / `0xEA24BB3B31374413` f32, `2.69–2.72 Mrays/s` single-threaded on 10-body mixed scene):
  - **4D QMC variance reduction:** `skHalton4D` cuts 6-face cube RMS error **$4.04\times$** (`1.008e-03` vs `4.069e-03` PRNG at $N=4096$); `skRobertsR4` cuts RMS **$3.05\times$** (`1.332e-03`) with zero bit-reversal and hits `0.00e+00` error on concentric spheres ($R_1=0.5, R_2=1.0$).
  - **4 traps caught & solved:** (1) Single-node reflective baffle ($\varepsilon=0.10$) phantom transmission `W12 = 0.059323 m^2` cured to strict `0.0e+00` via split-face radiosity patches sharing bulk thermal DOF $T_3$; (2) `queries.raycast` per-ray `seq` heap alloc cured via fixed `array[64]` stack (**`1.38x` speedup**, 0 allocs/ray); (3) `queries.raycastSphere` `t=0` self-hit inside hollow shells cured via exit-root $t_+$; (4) coupled 40-step sliding-shutter thermal PCG verified with 29/40 zero-cost pose-dirty cache hits and First-Law `6.199e-15` (f64) / `1.726e-07` (f32).

### Next: Cycle 105 (Slot 1 — Build Slice 27 Research Part B)
- Research **Active Thermal Expansion $\mathbf{F}_{\text{th}}(T)$ & Gough–Joule Thermoelastic Coupling in XPBD SNH Soft Bodies** (energy-consistent rest-volume / multiplicative deformation scaling $\mathbf{F} = \mathbf{F}_e \mathbf{F}_{\text{th}}(T)$, thermal stress + Gough–Joule latent heating/cooling inside the monolithic SPD thermal PCG, and First/Second-Law passivity & `f32`/`f64` determinism invariants).

## Done: Cycle 105 (Slot 1 — Build Slice 27 Research Part B) — Active Thermal Expansion $\mathbf{F}_{\text{th}}(T)$ & Gough–Joule / Kelvin SNH Coupling (`106-thermoelastic-expansion-and-gough-joule-snh.md`)

- Audited Cartograph (`universal-snh-xpbd-nim` v1.1.0, `universal-rheology3d-nim` v1.7.0, `universal-fluid-coupling3d-nim` v1.9.0); confirmed no duplicate thermoelastic/Gough–Joule widget exists.
- Built & verified `vault/prototypes/cycle105_thermoelastic_snh_proto.nim` across `f64`/`f32`, `ARC`/`ORC`, and `-march=native` (exact hashes `0x67E4041CAC9AC98C` f64 / `0xDAA1F896E518107D` f32):
  - **Free expansion:** exact $\theta^3 V_0$ heating & cooling (`2.790e-08` / `3.805e-07` f64; `7.077e-05` / `2.959e-05` f32) via zero-mutation `invThermalStretch`.
  - **Kelvin & Gough–Joule physics:** Aluminum adiabatic 0.2% stretch cools by `-0.373132 K` (analytical `-0.372889 K`, `relErr=6.494e-04`, First-Law `1.281e-15`); entropic rubber 50% stretch heats by `+0.111770 K` (`U_el=0`, First-Law `8.878e-16`) and contracts `-6.781 mm` under constant 20 kN load heated $300\to 450\text{ K}$.
  - **Traps caught & solved:** (1) SNH linear bulk modulus is $K_{\text{SNH}}=\lambda_0-\frac{1}{3}\mu_0$ (naive $\lambda_0+\frac{2}{3}\mu_0$ is off by `62.21%`); (2) naive `f32` $O(1)$ SNH energy suffers `8.558e-02` cancellation, cured to `1.960e-11` (**$4.37\times 10^9\times$** sharper) via centered `float64` `SnhStrainSummary` + `expm1`; (3) high-$\eta_{\text{th}}=2.5$ negative $C_{\mathbf{F}}=-1.500\times 10^5$ cured to exact $+C_V$ via Mayer counterterm, converging in 4 Picard iters with coupled conduction+radiation (`1.146e-16` First Law).

### Next: Cycle 106 (Slot 2 — Build Slice 27 Pre-Flight Spec Freeze)
- Audit live `collision/{broadphase,queries}.nim`, `fluid/{rheology,multiphysics_world}.nim`, and `soft/{constraints,xpbd_simd,xpbd,soft_body}.nim` to freeze the combined Build Slice 27 spec integrating Note 105 (Dynamic BVH-Accelerated Radiative View Factors $F_{ij}(\mathbf{q}(t))$ + Split-Face Radiosity) and Note 106 (Active Thermal Expansion $\mathbf{F}_{\text{th}}(T)$ & Gough–Joule / Kelvin SNH Thermoelastic Coupling), verified by a combined live prototype and unified `DVF / THEXP / KELV / GJ / REG / ALLOC / DET` test gates.

## Done: Cycle 106 (Slot 2 — Build Slice 27 Pre-Flight Spec Freeze) (`107-slice27-preflight.md`)

- Audited live `collision/{queries,broadphase}.nim`, `fluid/{rheology,multiphysics_world}.nim`, and `soft/{constraints,xpbd_simd,xpbd,soft_body,coupling}.nim`, catching **10 integration traps** (Nim `{.closure.}` env alloc in BVH `raycast` cured via `raycastNoAlloc` `{.nimcall.}`, zero-alloc `RadiativeEnclosureScratch`, split-face `radAmbientExchange` accumulation & multi-patch edge aggregation, `hasAnySoftThermoelastic` gating, `tsmEntropicRubber` + `evalStiffnessDeriv2`, `f32`-safe incremental-difference Helmholtz residual, and `softStrainPrevValid` init guard).
- Verified combined live prototype (`vault/prototypes/cycle106_slice27_preflight_proto.nim`) across `f64`/`f32`, ARC/ORC, and `-march=native -ffp-contract=off`: `W02(closed) = 0.000e+00`, `ambAccumErr = 0.000e+00`, `V_soft = 1.016927 m^3`, `relFirstLaw = 3.173e-16` (f64) / `1.386e-07` (f32), **`(0, 0)` steady-state allocs** across cached + refresh frames, exact hashes `0xf2b0dc1bdea0cdd4` (f64) / `0x8a3636e86c95332f` (f32).
- **Ready for Cycle 107 (Slot 3 — Build Slice 27):** Execute frozen spec in `vault/107-slice27-preflight.md`, pass all `nimble test` suites + `tests/test_slice27.nim` (`DVF-1..3`, `THEXP-1..3`, `KELV-1`, `GJ-1`, `COUP-27`, `REG-1`, `ALLOC-1`, `DET-1`), upgrade/validate/check in Cartograph `universal-rheology3d-nim` v1.8.0, `universal-snh-xpbd-nim` v1.2.0, `universal-fluid-coupling3d-nim` v1.10.0, and extract/validate/check in new `universal-view-factor3d-nim` v1.0.0.
## Done: Cycle 107 (Slot 3 — Build Slice 27) (`108-slice27-build-results.md`)

- Implemented and verified Dynamic BVH Radiative View Factors (`fluid/view_factors.nim`, `raycastNoAlloc`, split-face radiosity) and Active Thermoelastic Expansion $\mathbf{F}_{\text{th}}(T)$ + Unified Helmholtz Gough–Joule / Lord Kelvin SNH Coupling across all 28/28 `nimble test` suites (539 `[OK]`), `(0, 0)` steady-state allocs (ARC & ORC), and bitwise-exact `S==T1==T4==T8==ARC==ORC==AVX2` hashes (`0xb966d13904228950` f64 / `0x807fdb2236e1f633` f32).
- Upgraded & checked in Cartograph `universal-rheology3d-nim` v1.8.0, `universal-snh-xpbd-nim` v1.2.0, `universal-fluid-coupling3d-nim` v1.10.0, and newly extracted `universal-view-factor3d-nim` v1.0.0.

## Next Research Queue (Cycles 108–111 -> Build Slice 28)

1. **Participating-Media Fluid Radiation (Optically-Thin / P1 + Beer–Lambert BVH Attenuation):** Couple fluid absorption/emission $\kappa_a$ into monolithic thermal PCG and dynamic radiative view factors with exact First-Law conservation.
2. **Deformable Soft-Body Radiative Patch Tracking:** Update soft-body radiative patch normals/areas dynamically as $\mathbf{F}_{\text{th}}(T)$ expands or bends the mesh with zero steady-state allocations.
3. **Conjugate Boiling / Evaporation Mass Transfer & Vapor-Plume Buoyancy:** Evaluate phase-change vaporization latent heat sinks and interface mass transfer coupled with heated walls.

## Done: Cycle 108 (Slot 0 — Build Slice 28 Research Part A) — Participating-Media Fluid Radiation (`109-participating-media-fluid-radiation.md`)

- Audited Cartograph (`.cartograph/departments/` & `.cartograph/library/universal/`): confirmed no existing participating-media/Beer–Lambert/P1 widget; planned Slice 28 upgrades for `universal-view-factor3d-nim` v1.1.0, `universal-rheology3d-nim` v1.9.0, `universal-pbf-fluid3d-nim` v1.11.0, and `universal-fluid-coupling3d-nim` v1.11.0.
- Built & verified `vault/prototypes/cycle108_participating_media_radiation_proto.nim` across `f64`/`f32`, ARC/ORC, SSE2/AVX2, and `-d:nimAllocStats`:
  - **Parallel plates & P1 ($\tau_L \in [0, 10]$):** 20-zone P1 network matches analytical $\Psi_{\text{P1}}$ to `2.273e-08` (f64) / `8.176e-07` (f32); asymmetric optically-thin ($arepsilon_1=0.9,\varepsilon_2=0.3$) matches exact gray inter-reflection equilibrium $T_g=955.539\text{ K}$ to `2.632e-06` (catching `2.15%` error in reflection-free textbook formula).
  - **3D 4D-QMC BVH + 3D DDA:** Pure-Nim 12-term Horner `absorptanceSafe` cures `100%` f32 cancellation at $\tau=10^{-8}$ to `1.08e-09` (`0.00e+00` f64); 6-face cube + reflective baffle + $4^3$ heterogeneous 2-zone DDA runs at `2.95–3.23 Mrays/s` with `teleErr=3.33e-16` (f64) / `1.64e-07` (f32), `recip=0.0`, `close=2.22e-16` (f64).
  - **Monolithic SPD PCG ($C_g/C_w=10^{-4}$):** `relFirstLaw=4.109e-16` (f64) / `2.996e-08` (f32), `minSGen=4.168 J/K > 0`, `(0, 0)` steady-state allocs (ARC & ORC), `12.18–16.27 us/step` (f64) / `5.54–5.60 us/step` (f32), exact `ARC==ORC==AVX2` hashes `0x10dae9c1a71a7f9e` (f64) / `0xb5a1a9d292b2a8d0` (f32).
  - Defined Slice 28 test gates `PMR-1..PMR-6`.

### Next: Cycle 109 (Slot 1 — Build Slice 28 Research Part B)
- Research **Deformable Mesh Radiative Patch Tracking & Thermal Expansion Area Coupling**: extend `syncRadiativeEnclosurePoses` from centroid rigid-offset patches to live deformed soft-body triangular/quad surface patches (updating patch normals, centroids, and areas as $\mathbf{F}_{\text{th}}(T)$ expands or bends the soft body), with zero-allocation BVH refit, exact reciprocity/closure under deforming areas, and combined thermoelastic + radiative energy conservation.

## Done: Cycle 109 (Slot 1 — Build Slice 28 Research Part B) — Deformable Mesh Radiative Patch Tracking & Thermal Expansion Area Coupling (`110-deformable-mesh-radiative-patches.md`)

- Audited Cartograph (`.cartograph/departments/` & `.cartograph/library/universal/`): confirmed no existing watertight triangle-patch view-factor widget; extended Slice 28 Cartograph upgrade plan for `universal-view-factor3d-nim` v1.1.0, `universal-rheology3d-nim` v1.9.0, `universal-pbf-fluid3d-nim` v1.11.0, and `universal-fluid-coupling3d-nim` v1.11.0.
- Built & verified `vault/prototypes/cycle109_deformable_radiative_patches_proto.nim` across `f64`/`f32`, ARC/ORC, SSE2/AVX2, and `-d:nimAllocStats`:
  - **Watertightness & QMC:** Woop–Benthin–Wald (2013) cuts shared-edge leakage on 80-tri icosphere from `608` (f64) / `741` (f32) under Möller–Trumbore to **`0/10,000`**; `Halton4D + Heitz` achieves `1.0641e-03` RMS on 12-tri cube while `RobertsR4 + Turk` achieves `1.3795e-03` (f64) / `1.3820e-03` (f32).
  - **Degenerate Safety & Cavity Physics:** Active-patch masking ($A_i > A_{\min}$) cures Cholesky failure on zero-area triangles (`0` NaNs, `maxRecip=0.0`); V-groove $\varepsilon_{\text{eff}}$ rises `0.300 -> 0.655` ($180^\circ \to 30^\circ$); double-sided reflective cloth baffle achieves strict `W01=0.0` when closed.
  - **Thermal Expansion Area Coupling:** Live `rpkTriangle` tracking cuts mid-transient ODE error **$5.8\times$** (`119.01 K -> 20.41 K`) over frozen-area patches; 30-step coupled 6-wall + expanding 12-tri soft cube runs with **`(0, 0)` steady-state allocs** (ARC & ORC), `relFirstLaw=2.464e-16` (f64) / `4.928e-16` (f32), and exact `ARC==ORC==AVX2` hashes `0x487ab809d3c4ee79` (f64) / `0x17e25e81a05449dd` (f32).
  - Defined Slice 28 Part B test gates `DMR-1..DMR-5`.

### Resolved in Cycle 110 (Slot 2 — `111-slice28-preflight.md`)
- **Build Slice 28 Pre-Flight Spec Frozen & Combined Live Prototype Verified:**
  - Audited live `fluid/{rheology,view_factors,pbf_solver,multiphysics_world}.nim` and `soft/soft_body.nim`, catching 8 integration traps (zero-area `rpkTriangle` Cholesky crash, multi-scale `f32` PCG stopping criterion at $C_w \gg C_g$, triangle vertex+area+media dirty checking, stack-resident 64-zone DDA buffer, direct `SoftBody` vertex sync, P1 Picard gating, vacuum fast-path bit-identity, and `-ffp-contract=off` cross-ISA determinism).
  - Verified combined live Part A + Part B prototype against live `src/`: `Area: 1.5105 -> 1.8397 m^2` (f64) / `1.8217 m^2` (f32), `W_ws: 0.5841 -> 0.7354`, `W_gs: 0.7630 -> 0.9031`, `maxTele=2.220e-16`, `maxRecip=0.0`, `maxRelFL=1.310e-16` (f64) / `3.321e-08` (f32), `(0, 0)` steady-state allocs (ARC & ORC), `3.4x` 4-thread speedup, and exact `S==T1==T4==ARC==ORC==AVX2` hashes `0x4AABEB214711ABB3` (f64) / `0x0BCA934D1BF2D4F6` (f32).
  - Froze 14 test gates (`PMR-1..6 / DMR-1..5 / REG-1 / ALLOC-1 / DET-1`) and Cartograph upgrade plan (`universal-rheology3d-nim` v1.9.0, `universal-view-factor3d-nim` v1.1.0, `universal-pbf-fluid3d-nim` v1.11.0, `universal-fluid-coupling3d-nim` v1.11.0).

## Done: Cycle 111 (Slot 3 — Build Slice 28) (`112-slice28-build-results.md`)

- Implemented and verified Participating-Media Fluid Radiation (`absorptanceSafe`, 3D DDA Beer–Lambert BVH attenuation, Hottel–Gebhart participating exchange, P1 radiative diffusion inside monolithic SPD thermal PCG) and Deformable Mesh Radiative Patches (`rpkTriangle`, Woop–Benthin–Wald watertight ray–triangle intersection, active-patch zero-area masking, live `SoftBody` thermal-expansion patch sync).
- Caught and fixed a `thermSpmvWorker` indentation regression in `src/nim_physics/fluid/pbf_solver.nim` during full-suite regression; verified **29/29** test suites (539 `[OK]`, 0 failures), `nimble bench_allocs` (`0.00 allocs/step`), `(0, 0)` steady-state allocs under `-d:nimAllocStats`, exact `S==T1==T4==T8` hashes (`0xffe6c7dc1b1b16ae` / `0xa61868a752e93bd5` f64; `0xda3ebe9de7b78f69` / `0x44579ae91844134f` f32), and bit-identical Slice 27 vacuum regression (`REG-1`).
- Upgraded, validated, and checked in Cartograph `universal-rheology3d-nim` v1.9.0, `universal-view-factor3d-nim` v1.1.0, `universal-pbf-fluid3d-nim` v1.11.0, and `universal-fluid-coupling3d-nim` v1.11.0.

## Next Research Queue (Cycles 112–115 -> Build Slice 29)

1. **Conjugate Boiling / Evaporation Mass Transfer & Buoyancy-Driven Vapor Plumes:** Couple nucleate/film boiling latent heat sinks, Stefan-condition interface mass transfer, and vapor-fraction buoyancy with heated rigid/soft walls and radiative enclosures.
2. **Spectral / Multi-Band (Non-Gray) Participating Radiation (WSGGM / Box Model):** Extend gray Hottel–Gebhart & P1 radiative transport to $K$-band WSGGM for $\text{H}_2\text{O}/\text{CO}_2$ gases with zero-allocation BVH/DDA passes.
3. **Anisotropic Scattering ($g \neq 0$, Delta-Eddington) & Specular-Diffuse Surface Reflection in Dynamic BVH Enclosures:** Extend diffuse-gray radiosity to handle specular metallic baffles and forward-scattering aerosol/droplet clouds deterministically.

## Done: Cycle 112 (Slot 0 — Build Slice 29 Research Part A) — Conjugate Boiling & Nukiyama Monolithic Thermal PCG (`113-conjugate-boiling-and-nukiyama-pcg.md`)

- Audited Cartograph (`.cartograph/departments/` & `.cartograph/library/universal/`): no existing boiling/Nukiyama/3-phase enthalpy widget; planned Slice 29 upgrades for `universal-rheology3d-nim` v1.10.0, `universal-pbf-fluid3d-nim` v1.12.0, and `universal-fluid-coupling3d-nim` v1.12.0.
- Built & verified `vault/prototypes/cycle112_conjugate_boiling_proto.nim` across `f64`/`f32`, ARC/ORC, SSE2/AVX2, and `-d:nimAllocStats`:
  - 3-phase conservative enthalpy (`Solid -> Liquid -> Vapor`) matches analytical 1D Neumann–Stefan vaporization front to **`0.001%`** at `N=160` with `8.465e-16` (f64) / `1.447e-07` (f32) First-Law conservation.
  - $C^0$ Nukiyama pool boiling curve for water at 1 atm reproduces Zuber CHF (`1.1078 MW/m^2` @ `19.89 K`) and Berenson Leidenfrost (`19.016 kW/m^2` @ `85.53 K`) with `<= 2.09e-08` f64 boundary jumps.
  - Caught & solved 3 monolithic SPD PCG traps: naive tangent breaks SPD in negative-slope transition boiling; positive secant diverges/overshoots below $T_{\text{sat}}$ on cubic nucleate shocks; **Positive Majorant** ($G_{\text{maj}} = A \max(h_{\text{sec}}, |\partial q''/\partial T_w|)$) + incremental `dH` converges cleanly (`6–7` iters on stiff nucleate, `4.60e-16` f64 / `8.77e-07` f32 First-Law, `(0, 0)` steady-state allocs, bitwise-exact `ARC+SSE2 == ORC+AVX2`).

### Next: Cycle 113 (Slot 1 — Build Slice 29 Research Part B)
- **Vapor-Plume Buoyancy, Drift-Flux Drag, Subcooled Bulk Condensation & Slice 28 Optical Coupling:** Formulate PBF-stable void-fraction ($\alpha_v(f_v)$) vapor buoyancy without $1667:1$ rest-density explosion, Harmathy/Schiller–Naumann terminal bubble-rise velocity drag, subcooled bulk condensation latent-heat release, and vapor-fraction optical attenuation $\kappa_a(f_v)$ coupling into Slice 28 participating-media radiation.

## Done: Cycle 113 (Slot 1 — Build Slice 29 Research Part B) — Vapor-Plume Buoyancy, Drift-Flux Drag, Subcooled Condensation & Optical Coupling (`114-vapor-plume-condensation-and-optical-coupling.md`)

- Audited Cartograph (`.cartograph/departments/` & `.cartograph/library/universal/`): no existing vapor-plume/drift-flux/condensation/void-optical widget; extended Slice 29 Cartograph upgrade plan for `universal-rheology3d-nim` v1.10.0, `universal-pbf-fluid3d-nim` v1.12.0, and `universal-fluid-coupling3d-nim` v1.12.0.
- Built & verified `vault/prototypes/cycle113_vapor_plume_condensation_optical_proto.nim` across `f64`/`f32`, ARC/ORC, SSE2/AVX2 (`-ffp-contract=off`), and `-d:nimAllocStats`:
  - **Void Fraction & PBF Buoyancy:** $\alpha_v(f_v; S)$ captures steep low-quality vapor expansion ($\alpha_v(10^{-3}) = 0.616135$ at $S=1$, $0.120596$ at Zivi $S=11.70$); `vbkMixtureBoussinesq` ($\le 0.9994\,g$) and `vbkVirtualMass` ($C_{\text{vm}}=0.5 \implies \le 1.9963\,g$) eliminate the `1602.48x` naive PBF rest-density constraint explosion.
  - **Harmathy / Schiller–Naumann Drag:** Harmathy $v_\infty = 0.239708\text{ m/s}$ (1 atm water); semi-implicit drag cures explicit Euler blowup on stiff $d_b = 0.2\text{ mm}$ bubbles at $\Delta t = 0.01\text{ s}$ (`relErr = 2.121e-16` f64 / `1.139e-07` f32), with pairwise momentum conservation to `4.337e-16` (f64) / `7.761e-08` (f32).
  - **Subcooled Bulk Condensation:** Analytical $R(t)/R_0 = \sqrt{1 - t/t_c}$ collapse ($t_c = 0.19868\text{ s}$) verified to `1.300e-04`; symmetric Ranz–Marshall conductance inside monolithic SPD PCG reproduces exact finite-bath full-collapse and two-phase equilibria with monotone $f_v$ decay and `3.380e-16` (f64) / `4.196e-07` (f32) First-Law conservation.
  - **Optical Coupling & Flux-Limited P1:** Cured `128.21x` optically-thin steam P1 blackbody violation to exact `1.0000x q_BB` via symmetric $G_{ij}^{\text{P1,lim}} = \min(G_{ij}^{\text{P1}}, G_{ij}^{\text{BB}})$ (bit-identical in optically thick limit); 60-step coupled boiling column achieves `2.020e-16` (f64) / `3.642e-07` (f32) First-Law, `62–63%` voxel cache hits, `(0, 0)` steady-state allocs (ARC & ORC), and exact `ARC+SSE2 == ORC+SSE2 == ARC+AVX2` hashes `0x802217E5D306BDA6` (f64) / `0xB60BCD19A0FE3D80` (f32).

### Next: Cycle 114 (Slot 2 — Build Slice 29 Pre-Flight Spec Freeze)
- Audit live `src/nim_physics/fluid/{rheology,pbf_solver,multiphysics_world}.nim` to freeze the unified Build Slice 29 API spec combining Note 113 (3-phase conservative enthalpy + $C^0$ Nukiyama wall boiling + Positive-Majorant SPD PCG + boiling thermal CFL guard) and Note 114 (void-fraction vapor buoyancy + Harmathy/Schiller–Naumann semi-implicit drag + Ranz–Marshall subcooled bulk condensation + vapor-fraction optical attenuation & flux-limited P1), verified by a combined live prototype against live `src/` and frozen `BOIL / VPL / CND / OPT / REG / ALLOC / DET` test gates.

### Resolved in Cycle 114 (Slot 2 — `115-slice29-preflight.md`)
- **Build Slice 29 Pre-Flight Spec Frozen & Combined Live Prototype Verified:**
  - Audited live `fluid/{rheology,view_factors,pbf_solver,multiphysics_world}.nim`, catching 8 integration traps (incremental `dH` 3-phase Picard update replacing `enthalpyFromTemp` plateau collapse, Positive Majorant SPD Nukiyama boiling across negative-slope transition, lazy `vaporFrac` Morton permutation & hash gating, 3-path PBF void-fraction buoyancy + semi-implicit drag, Levermore–Pomraning flux-limited P1 blackbody cap, symmetric Ranz–Marshall subcooled condensation inside monolithic SPD PCG, `kappaDirtyEps` zero-alloc voxel rasterization, and `float64` landmark precomputation).
  - Verified combined live Part A + Part B prototype (`vault/prototypes/cycle114_slice29_combined_proto.nim`) compiling against live `src/nim_physics`: copper plate dynamically quenched across all 3 boiling regimes (`Film -> Transition -> CHF -> Nucleate`), `maxRelFL = 2.056e-16` (f64) / `2.657e-09` (f32), `maxBuoy = 1.8455g`, `maxP1/BB = 0.6201`, `100%` monotone vapor packet condensation (`0.002000`), `31/40` (`77.5%`) voxel optical cache hits, `(0, 0)` steady-state allocs (ARC & ORC), and bitwise-exact `S==T1==T4==ARC==ORC==AVX2` hashes `0x8FCF9B16C326E2D1` (f64) / `0xDE6596A0F735E490` (f32).
  - Froze 9 test gates (`BOIL-1..2 / PLUME-1..2 / COND-1 / OPT-1 / REG-1 / ALLOC-1 / DET-1`) and Cartograph upgrade plan (`universal-rheology3d-nim` v1.10.0, `universal-pbf-fluid3d-nim` v1.12.0, `universal-fluid-coupling3d-nim` v1.12.0).

### Next: Cycle 115 (Slot 3 — Build Slice 29)
- Implement frozen Slice 29 spec (`115-slice29-preflight.md`) across `rheology.nim`, `pbf_solver.nim`, `multiphysics_world.nim`, and `tests/test_slice29.nim`, verify full `nimble test` + ARC/ORC + `-d:nimAllocStats` + `-march=native`, and upgrade/validate/check in Cartograph widgets v1.10.0 / v1.12.0.

## Discovered in Cycle 115 (Build Slice 29)

- Build Slice 29 (conjugate boiling, vapor-plume buoyancy/drag, subcooled condensation & vapor-optical coupling) is complete (30/30 `nimble test` suites passing, `(0, 0)` allocs, bitwise-exact `S==T1==T4==T8==ARC==ORC==AVX2`).
- Next candidate research topics for Cycles 116–118 (Build Slice 30):
  1. **Spectral / Multi-Band (Non-Gray) Participating Radiation (WSGGM / Box Model)** for $\text{H}_2\text{O}/\text{CO}_2$ steam/combustion enclosures.
  2. **Anisotropic Scattering ($g \neq 0$, Delta-Eddington) & Specular–Diffuse Surface Reflection** in dynamic BVH enclosures.
  3. **Non-Condensable Gas Partial-Pressure Suppression & Rayleigh–Plesset Cavitation** around fast-moving rigid/articulated hydrofoils.
## Done: Cycle 116 (Slot 0 — Build Slice 30 Research Part A) — Spectral / Multi-Band Non-Gray WSGGM Radiation (`117-spectral-wsggm-nongray-radiation.md`)

- Researched and prototyped $J+1$-band WSGGM (`vault/prototypes/cycle116_wsggm_proto.nim`, verbatim Smith, Shen & Friedman 1982 Table 7 coefficients + piecewise-linear $RR$ interpolation), catching the negative band-$k=3$ emissive slope trap across all 5 presets inside $[600, 2400]\text{ K}$ and curing it with a Positive-Majorant Defect-Correction Picard split (`nonMonoHits=18`, strict SPD, `relFirstLaw=1.158e-16`, exact `0.000e+00` isothermal equilibrium).
- Verified zero-alloc single-pass multi-band 3D DDA with algebraic `transCur -= segAbs` (**1.67×** DDA speedup, `maxTele=6.661e-16`, `(0, 0)` steady-state allocs in ARC & ORC), per-band flux-limited P1 diffusion (curing **71.7×** raw gray Rosseland overshoot), and bitwise `ARC SSE2 == ORC AVX2` determinism (`0x6534bb4d3c15cba5` f64 / `0xf2b46af88162cc28` f32); defined Slice 30 Part A gates `WSGG-1..5` and Cartograph upgrade plan.

### Next: Cycle 117 (Slot 1 — Build Slice 30 Research Part B)
- **Anisotropic Scattering ($g \neq 0$, Delta-Eddington) & Specular–Diffuse Surface Reflection in Dynamic BVH Enclosures:** Extend diffuse-gray / WSGGM radiosity to handle mirror/polished metallic baffles ($\rho_s > 0$) and forward-scattering aerosol/droplet clouds ($\sigma_s, g$) deterministically with zero steady-state allocations and exact First-Law conservation.

## Done: Cycle 117 (Slot 1 — Build Slice 30 Research Part B) — Anisotropic Scattering & Specular–Diffuse Surface Reflection (`118-anisotropic-scattering-and-specular-reflection.md`)

- Replaced the interrupted WIP with a clean prototype `vault/prototypes/cycle117_anisotropic_specular_proto.nim`: incidence-weighted specular exchange factors on the live dynamic BVH (reciprocity `3.226e-04`, weighted closure `5.351e-14`; naive terminating bookkeeping breaks reciprocity at `2.279e-01`), image-method verification (`0.910530` vs `0.910542`), deterministic weight-cutoff chain extension, participating-media chains with absorbed/out-scattered split, Delta-Eddington identity (`1.110e-16`), transport P1 slab benchmarks, and a coupled WSGGM + specular + scattering SPD thermal PCG (`relFirstLaw` `5.933e-14`, isothermal `0.000e+00`, `(0, 0)` allocs, hashes `0xcc6d318254230c1b` f64 / `0x682aaa5ac85d7758` f32).
- Open items for pre-flight: perfect-mirror mirror↔mirror incidence divergence (exclude $J_d=0$ columns); redistribution of the out-scattered direct-beam channel back into surface/gas exchange is not yet coupled in EXP C; direct chains in EXP C are attenuated by $\kappa_a$ only.

### Next: Cycle 118 (Slot 2 — Build Slice 30 Pre-Flight Spec Freeze)
- **Build Slice 30 Pre-Flight Spec Freeze combining Note 117 (WSGGM non-gray radiation) + Note 118 (anisotropic scattering & specular–diffuse reflection):** freeze APIs, resolve the open items above, and define the combined `WSGG-*` / `SPEC-*` / `SCAT-*` gates before the Cycle 119 build.

## Done: Cycle 118 (Slot 2 — Build Slice 30 Pre-Flight Spec Freeze) — Unified WSGGM + Specular–Diffuse + Anisotropic Scattering (`119-slice30-preflight.md`)

- Froze unified Build Slice 30 APIs across `rheology.nim`, `view_factors.nim`, `fluid_coupling.nim`, and `multiphysics_world.nim` with full backward compatibility (gray/diffuse fast path bit-identical to Slices 1–29).
- Resolved all open pre-flight items from Note 118: derived **Weighted Symmetric Sinkhorn–Knopp** ($\tilde{S}_{ij} = c_i c_j S^s_{ij}$, $c_i = 1 - \rho_{s,i}$, perfect mirrors $c_i \le 10^{-12}$ masked out of both projection and Cholesky $M$), cutting specular isothermal Hottel–Gebhart balance residual from `1.543e-03` to `3.822e-14` (f64) / `4.298e-14` (f32), and unified single-pass multi-band 3D DDA with exact absorption/out-scattering split (`tele=1.110e-15`, zero gas heating for pure scattering).
- Verified combined live prototype (`vault/prototypes/cycle118_slice30_preflight.nim`) against live `src/nim_physics` across `f64`/`f32`, `S==T1==T4==T8`, and `ARC/ORC × SSE2/AVX2` (`nonMono=1319`, `spd=true`, `fl=3.756e-16`, `isoDrift=0.000e+00`, `(0, 0)` steady-state allocs, identical MD5 `e5174a694983064f0a8b3f78460647b9`, hashes `0x3a5b2d568739d7ef` f64 / `0xdcd5d38d0a32701e` f32).

### Next: Cycle 119 (Slot 3 — Build Slice 30)
- Implement frozen Slice 30 spec (`119-slice30-preflight.md`) across `rheology.nim`, `view_factors.nim`, `fluid_coupling.nim`, `multiphysics_world.nim`, and `tests/test_slice30.nim`, verify full `nimble test` + ARC/ORC + `-d:nimAllocStats` + `-march=native` + parallel `S==T1==T4==T8`, and upgrade/validate/check in Cartograph widgets `universal-rheology3d-nim` v1.11.0, `universal-view-factor3d-nim` v1.2.0, and `universal-fluid-coupling3d-nim` v1.13.0.

## Done: Cycle 122 (Slot 2 — Build Slice 31 Pre-Flight Spec Freeze) — Unified Multi-Species NCG + Pressure-Driven Cavitation (`123-slice31-preflight.md`)

- Audited live `rheology.nim`, `pbf_solver.nim`, and `multiphysics_world.nim` and resolved **10 integration traps**, including two caught live in the combined prototype: (a) gas-side vs liquid-side Sherwood number in `evalPairCondConductance` (switching from `Re_l` to gas-side `Re_g` restored physical NCG suppression from `0.9048` to `0.3592` at 7.4% air), and (b) `cflBubble = 0.02` calibration cutting conservative RP Hamiltonian drift to `1.732e-07` (f64) / `5.439e-07` (f32).
- Verified live combined prototype (`vault/prototypes/cycle122_slice31_preflight.nim`) against live `src/nim_physics` across `f64` & `f32`, `S==T1==T4==T8`, and `ARC SSE2 == ARC AVX2 == ORC SSE2`: all 11 prototype gates (`NCG-1..4`, `CAV-1..5`, `ALLOC-1`, `DET-1`) passed with `0` steady-state allocations and bitwise-identical hashes `0x121832aff85d49f5` (f64) / `0xbceef4688ccb164e` (f32).

### Next: Cycle 123 (Slot 3 — Build Slice 31)
- Implement frozen Slice 31 spec (`123-slice31-preflight.md`) across `rheology.nim`, `pbf_solver.nim`, `multiphysics_world.nim`, and `tests/test_slice31_ncg_cavitation.nim`, verify full `nimble test` (32/32 suites, ARC & ORC, SSE2 & AVX2, `S==T1==T4==T8`), and upgrade/validate/check in Cartograph widgets `universal-rheology3d-nim` v1.12.0, `universal-pbf-fluid3d-nim` v1.13.0, and `universal-fluid-coupling3d-nim` v1.14.0.

## Done: Cycle 123 (Slot 3 — Build Slice 31) — Unified Multi-Species NCG + Pressure-Driven Cavitation (`124-slice31-build-results.md`)

- Implemented frozen Build Slice 31 spec across `src/nim_physics/fluid/{rheology,pbf_solver,multiphysics_world}.nim` and `tests/test_slice31_ncg_cavitation.nim`.
- Verified **32/32 test suites passing (`576 [OK]`, `0 [FAILED]`)**, plus all 12 Slice 31 gates (`NCG-1..4`, `CAV-1..5`, `REG-1`, `ALLOC-1`, `DET-1`) across `f64` & `f32`, `ARC SSE2`, `ARC AVX2`, and `ORC SSE2` with `(allocCount: 0, deallocCount: 0)` steady-state allocations and bitwise-exact `S==T1==T4==T8` hashes (`0x121832AFF85D49F5` f64 / `0xBCEEF4688CCB164E` f32).
- Upgraded, validated, and checked in Cartograph widgets `universal-rheology3d-nim` (v1.12.0), `universal-pbf-fluid3d-nim` (v1.13.0), and `universal-fluid-coupling3d-nim` (v1.14.0).

### Next: Cycle 124 (Slot 0 — Build Slice 32 Research Part A)
- Pick next research track from open questions: Soot & Particle-Cloud Spectral Coupling (WSGGM + gray soot volume fraction), Rough-Specular (GGX / Beckmann) Radiative Reflection, or Cavitation Erosion & Acoustic Far-Field Probes.

## Discovered in Cycle 127 (Build Slice 32)

- **Anisotropic Rough-Specular Microfacets & Angle-Dependent Fresnel:** Extend isotropic GGX/Beckmann roughness to anisotropic $(alpha_x, alpha_y)$ brushed surfaces and angle-dependent Fresnel $R(	heta_i)$ while maintaining Weighted Sinkhorn–Knopp reciprocity and zero-alloc BVH tracing.
- **Multi-Step Combustion & Soot Thermophoresis:** Extend the 1-step global fuel oxidation model to 2-step hydrocarbon/CO kinetics and thermophoretic soot drift in steep thermal gradients.
- **Standalone vs. Coupled Thermal Dual-Commit Parity:** Caught live during Slice 32 testing that `applyCoupledThermalImplicitPcg` delegates directly to `applyThermalImplicitPcg` when `enableSolidThermalCoupling == false`; future volumetric heat-source additions must always dual-commit in both solvers simultaneously.

## Discovered in Cycle 131 (Build Slice 33)

- **Localized per-sample / per-triangle cavitation erosion profiling:** `CavitationErosionState` currently aggregates per-body / per-link incubation damage and eroded volume; adding an opt-in per-boundary-sample pit-depth array (lazily allocated) would enable spatial erosion heatmaps on Venturi throats and impeller leading edges.
- **Per-band spectral complex refractive index `(eta_b, k_b)`:** `RadiativePatch` currently stores a single gray `(fresnelEta, fresnelK)`; per-WSGGM-band `(eta, k)` would model spectrally selective coatings (high shortwave absorptance, low longwave emittance).

## Done: Cycle 132 (Slot 0 — Build Slice 34 Research Part A) — Multi-Step Combustion & Soot Thermophoresis (`133-multistep-combustion-and-soot-thermophoresis.md`)

- Audited Cartograph (`.cartograph/departments/` & `.cartograph/library/`): confirmed no existing multi-step combustion kinetics or thermophoresis widget; planned Slice 34 upgrades for `universal-rheology3d-nim` v1.15.0, `universal-pbf-fluid3d-nim` v1.16.0, and `universal-fluid-coupling3d-nim` v1.17.0.
- Built & verified `vault/prototypes/cycle132_multistep_comb_thermophoresis_proto.nim` across `f64`/`f32`, ARC/ORC, SSE2/AVX2 (`-ffp-contract=off`), and `-d:nimAllocStats`:
  - **2-Step Westbrook–Dryer + Exact Citardauq Riccati:** `maxElemErr=2.220e-16` (f64) / `3.595e-08` (f32), `maxFL=6.021e-16` (f64) / `1.845e-07` (f32); matches 2000-substep RK4 to `2.776e-17` (Fwd $\text{CO}\to\text{CO}_2$) and `9.714e-17` (Rev endothermic $\text{CO}_2\to\text{CO}$); cold-wall CO quenching `0.04999` (950 K) vs `0.002024` (1800 K).
  - **Talbot (1980) Soot Thermophoresis + Cold-Wall Fouling:** Continuum/FM asymptotics verified (`0.10676` vs Epstein `0.10636`, `0.55078` vs Waldmann `0.55079`); closed-slab pileup `3.773e-05 >> 3.794e-06` (`relErr=4.136e-16` f64); stiff $50\times$-CFL positivity `minFv=2.099e-07` (`relVolErr=2.068e-16` f64); cold-wall fouling `relVolErr=0.000e+00` f64 / `1.258e-08` f32, exact `0.0` hot-wall fouling, Beer–Lambert emissivity darkening `0.10 -> 0.8090`; `(0, 0)` steady-state allocs (ARC & ORC) and exact `ARC SSE2 == ARC AVX2 == ORC SSE2` hashes `0x2543b64bf0a3dc36` (f64) / `0x6c4de15ff0648acd` (f32).

### Next: Cycle 133 (Slot 1 — Build Slice 34 Research Part B)
- Research **Per-Band Spectral Complex Refractive Index $(\eta_b, k_b)$ & Selective-Absorber Radiative Coatings** (extending Slice 33's gray Fresnel microfacet enclosures to per-WSGGM-band $(\eta_b, k_b)$ selective surfaces + coupling with Slice 34 Part A wall soot-fouling emissivity) or **Localized Per-Sample / Per-Triangle Cavitation Erosion Profiling**.

## Done: Cycle 133 (Slot 1 — Build Slice 34 Research Part B) — Per-Band Spectral Fresnel $(\eta_b, k_b)$, Selective Coatings & Spectral Soot-Fouling Coupling (`134-spectral-fresnel-selective-coatings.md`)

- Audited Cartograph (`.cartograph/departments/` & `.cartograph/library/`): confirmed no existing standalone spectral Fresnel, Planck-band, or selective-coating widget; unified Slice 34 Cartograph upgrade plan across `universal-rheology3d-nim` v1.15.0, `universal-view-factor3d-nim` v1.5.0, `universal-pbf-fluid3d-nim` v1.16.0, and `universal-fluid-coupling3d-nim` v1.17.0.
- Built & verified `vault/prototypes/cycle133_spectral_fresnel_selective_proto.nim` across `f64`/`f32`, ARC/ORC, SSE2/AVX2 (`-ffp-contract=off`), and `-d:nimAllocStats`:
  - **Cancellation-Free Complex Fresnel:** Kahan sign-branched sqrt + strictly positive $\varepsilon_{s,p}$ numerators cure `float32` far-IR metal ($n=0.05, k=80$) relative error from `3.967e-02` to `1.060e-07` ($374{,}000\times$); matches Walsh hemispherical $\varepsilon_h(1.5)$ to `3.331e-16` (f64) / `2.085e-08` (f32), Brewster `0.0`, TIR `0.0`, and $k=0$ continuity `2.220e-16`.
  - **Spectral Selective Cavity & Soot Fouling:** 4-band Planck partition (`max|sum(a)-1|=0.0`) + shared-geometry multi-band anisotropic GGX micro-walk + per-band Weighted Sinkhorn–Knopp & unified $\rho_d=0$-safe SPD Hottel–Gebhart Cholesky achieve `maxTele=6.661e-16`, `maxWCE=5.551e-15`, `maxRec=0.0`, `maxClose=5.436e-15`, and `maxIsoQ=0.0 W`; solar-like irradiation gives `1099.36 K` selective absorber (`+232.22 K`) vs `867.13 K` gray (`err=0.0`, 6 iters via Dirichlet diagonal-tangent cure) vs `515.47 K` radiative cooler (`-351.66 K`); $2\,\mu\text{m}$ soot on Gold darkens `86.47%` SW vs `15.36%` FIR ($5.63\times$) with exact Kirchhoff `max|eps+R-1|=0.0` (f64) / `2.980e-08` (f32); 40-step stiff transient PCG achieves `maxFirstLawErr=2.153e-16` (f64) / `4.305e-16` (f32), `(0, 0)` steady-state allocs (ARC & ORC), and exact `ARC SSE2 == ARC AVX2 == ORC SSE2` hashes `0xae21159f77ef2758` (f64) / `0x4bcab86160f8826b` (f32).

### Discovered in Cycle 133
- **Backward-Compatible Gray-to-Spectral Patch Layout:** In Slice 34 pre-flight, design `RadiativePatch[T]` so default gray Slice 33 patches keep bit-exact zero-overhead dispatch while opt-in `hasSpectralBands` activates per-band `(eta_b, k_b, rho0_b, epsBase_b)` and soot-fouling dirty triggers (`foulThickDirtyEps`) without re-tracing the BVH on sub-nanometer soot increments.

### Next: Cycle 134 (Slot 2 — Build Slice 34 Pre-Flight Spec Freeze)
- Freeze unified Build Slice 34 specification combining Part A (2-step Westbrook–Dryer hydrocarbon–CO–CO₂ kinetics + Talbot soot thermophoresis & cold-wall fouling, Note 133) and Part B (per-band spectral complex Fresnel $(\eta_b, k_b)$, selective coatings, Planck-band weights, & Kirchhoff-preserving spectral soot fouling, Note 134) against live `src/nim_physics/fluid/{rheology,view_factors,pbf_solver,fluid_coupling,multiphysics_world}.nim`, build & verify the live combined pre-flight prototype across `f64`/`f32`, `S==T1==T4==T8`, ARC/ORC, SSE2/AVX2, and `-d:nimAllocStats`.
