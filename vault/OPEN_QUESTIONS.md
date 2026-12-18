# Open Research Questions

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
3. ~~**Cycle 26 (Slot 2) — Build Slice 7 Pre-Flight:**~~ **Completed in Cycle 26 (`027-slice7-preflight.md`)** — Unified API, 5 codebase traps caught, `SIMD-1..5` / `CCD-1..4` / `REG-1` verification matrix, and Cartograph extraction plan (`universal-simd4-nim`, `universal-thin-shell-ccd-nim`) ready for **Cycle 27 (Slot 3 — Build Slice 7)**.

## Discovered in Cycle 23 (Build Slice 6)

- **Single-large-island parallelism + Wide-4 SIMD:** Multi-island `stepParallel` scales 2.6–4.3× on independent islands, but a single large connected pile forms 1 island. Next: graph-colored intra-island parallel batches + Box2D-v3-style wide-4 SIMD solver while preserving bitwise determinism.
- **EPA zero-alloc stack buffers:** `clipFacesToManifold` is now 0-alloc, leaving `epaPenetration` (`verts`/`faces`/`horizon` `seq`s) as the remaining heap allocation path for deep general-convex penetrations.
- **Parallel broadphase at 4k+ bodies:** `bvh_scaling_4096` takes 2.3–2.5 ms single-threaded; parallel AABB refit + batch pair queries are a natural next optimization.

## Discovered in Cycle 27 (Build Slice 7)

- **Auto-skip AoSoA packing for `float64` without `-d:useAvx2`:** Since `soColoredScalar` and `soColoredSimd` are 100% bitwise-identical, skipping AoSoA packing when `T is float64 and not useAvx2F64` avoids the 1.36× T=1 packing overhead while keeping full T=8 intra-island scaling and identical hashes.
- **Giant-island serial Amdahl bottleneck:** Broadphase pair-query, contact-cache merge, and 24-color graph coloring now dominate ~8–10 ms of a 1,000-body single-island pile step after Wide-4 SIMD + T=8 intra-island solve. Parallel broadphase + persistent/incremental coloring are the next speed multiplier.
- **Parallel swept thin-shell CCD query phase:** Parallelizing VF/EE ACCD narrowphase candidate evaluation into a deterministically sorted contact buffer before XPBD projection will unlock real-time 64×64+ self-colliding cloth.

## Post-Slice-7 Queue (Cycles 28–30 -> Build Slice 8)

1. ~~**Parallel Broadphase, LSD Radix Sort & Giant-Island Amdahl Profile:**~~ **Researched in Cycle 28 (`029-parallel-broadphase-radix-sort-and-amdahl-profile.md`)** — Empirical breakdown proved `colorConstraintsInto` (24 µs) and `buildIslandsInto` (41 µs) are NOT bottlenecks; parallel BVH + Box2D-v3 LSD radix sort (`universal-radix-sort64-nim`) yields 3.49×–4.65× speedup at T=8 with 100% exact pair identity, and fused parallel binary-search warm-start + `buildSolverContact` is bitwise-identical (`equalMem == true`). Uncovered a 4.24× T=8 spin-wait livelock regression in `ForkJoinPool` caller wait under `runColorPhaseParallel`.
2. ~~**`ForkJoinPool` Bounded Spin/Substep-Barrier Fix, Zero-Alloc Stack EPA, Parallel Swept Cloth CCD & `f64` Auto-Dispatch:**~~ **Researched in Cycle 29 (`030-pool-livelock-stack-epa-cloth-ccd-and-f64-dispatch.md`)** — `SubBarPark` (1 dispatch/substep + `SenseBarrier`) achieves 8.58 ms vs 34.32 ms `UnbSpin` (4.00×) on 9,524 contacts and 3.84× under +2 OS burn threads with 100% bitwise equality; 15.6 KB fixed-stack `epaPenetration` is 1.23×–1.25× faster with 0 heap allocs/overflows across 1,200 pairs; 48×48 cloth CCD profile proved `edgeBvh.queryPairs` is 47% (60.4 ms) of 128.5 ms, making 97.6% parallelizable when combined with Cycle 28's `queryPairsParallel` + LSD radix sort; `useWide4Kernel(T)` avoids 1.20× non-AVX2 `f64` packing tax while preserving 1.35× AVX2 `f64` speedup.
3. **Cycle 30 (Slot 2) — Build Slice 8 Pre-Flight Spec:** Unified API, invariants, and Cartograph widget extraction/upgrade plan (`universal-radix-sort64-nim`, `universal-dynamic-bvh3d-nim`, `universal-fork-join-pool-nim`) ready for **Cycle 31 (Slot 3 — Build Slice 8)**.

## Ready for Cycle 31 (Slot 3) — Build Slice 8 Implementation

- **Pre-Flight Spec Frozen in `031-slice8-preflight.md` (Cycle 30):**
  - Implement `universal-radix-sort64-nim` (new Cartograph widget) and upgrade `universal-fork-join-pool-nim` v1.1.0 (`callerParked` spin-then-park, `parallelTeam`, `SenseBarrier`), `universal-dynamic-bvh3d-nim` v1.1.0 (`queryLeafRange`), and `universal-gjk-epa3d-nim` v1.1.0 (15.6 KB stack `epaPenetration`).
  - Wire parallel broadphase + LSD radix merge, fused read-only `ContactCache` narrowphase, substep-level `SenseBarrier` intra-island dispatch, two-phase parallel cloth CCD, and `useWide4Kernel(T)` auto-dispatch across `world.nim`, `broadphase.nim`, `gjk_epa.nim`, `contact_cache.nim`, `simd4.nim`, and `soft/{soft_body,xpbd}.nim`.
  - Verify `S8-1..S8-8` and full `nimble test` suite across `float32`/`float64`, Debug/Release, ARC/ORC, and `-d:useAvx2`.
